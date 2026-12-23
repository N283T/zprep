//! zprep — biological assembly expansion, altloc conformer enumeration,
//! structure cleaning, covalent unit unification, and missing-residue sequence
//! mapping for mmCIF structures.

const commons = @import("zbiokit_commons");
pub const prep = commons.prep;
pub const compress = commons.io.compress;
pub const thread = commons.thread;
pub const batch = @import("batch.zig");

const std = @import("std");
const Allocator = std.mem.Allocator;

pub const AssemblyMode = union(enum) {
    asymmetric_unit,
    first,
    canonical,
    all,
    by_id: []const u8,
};

pub const OutputLayout = enum(u8) {
    /// Emit all conformers of an assembly in one multi-model mmCIF (`pdbx_PDB_model_num = 1..M`).
    multi_model,
    /// Emit one separate mmCIF file per conformer (`<stem>_asm<id>_<conformer>.cif[.gz]`).
    split,
};

pub const RunConfig = struct {
    assembly_mode: AssemblyMode = .first,
    prep_opts: prep.PrepOptions = .{},
    output_layout: OutputLayout = .multi_model,
    max_file_bytes: usize = 512 * 1024 * 1024,
};

pub const PreparedFileResult = struct {
    allocator: Allocator,
    ensembles: []prep.PreparedEnsemble,

    pub fn deinit(self: *PreparedFileResult) void {
        for (self.ensembles) |*e| e.deinit();
        self.allocator.free(self.ensembles);
        self.* = undefined;
    }

    pub fn totalConformers(self: *const PreparedFileResult) usize {
        var n: usize = 0;
        for (self.ensembles) |e| n += e.conformers.len;
        return n;
    }

    pub fn totalAtoms(self: *const PreparedFileResult) usize {
        var n: usize = 0;
        for (self.ensembles) |e| {
            for (e.conformers) |c| n += c.atoms.len;
        }
        return n;
    }
};

/// Prepare one or all biological assemblies (with optional altloc conformer expansion)
/// from an in-memory mmCIF slice (raw or gzip/zstd/lz4 compressed).
pub fn prepareBytes(allocator: Allocator, raw_bytes: []const u8, cfg: RunConfig) !PreparedFileResult {
    const decompressed = try compress.decompressMaybeSlice(allocator, raw_bytes, cfg.max_file_bytes);
    defer allocator.free(decompressed);
    return prepareMmcifText(allocator, decompressed, cfg);
}

/// Read a file from disk (raw or `.gz`/`.zst`/`.lz4`) and prepare requested assemblies/conformers.
pub fn prepareFile(allocator: Allocator, io: std.Io, path: []const u8, cfg: RunConfig) !PreparedFileResult {
    const data = try compress.readFileMaybeCompressed(allocator, io, path, cfg.max_file_bytes);
    defer allocator.free(data);
    return prepareMmcifText(allocator, data, cfg);
}

pub fn prepareMmcifText(allocator: Allocator, text: []const u8, cfg: RunConfig) !PreparedFileResult {
    switch (cfg.assembly_mode) {
        .asymmetric_unit => {
            var opts = cfg.prep_opts;
            opts.assembly = .asymmetric_unit;
            var arr = try allocator.alloc(prep.PreparedEnsemble, 1);
            errdefer allocator.free(arr);
            arr[0] = try prep.prepareMmcifEnsemble(allocator, text, opts);
            return .{ .allocator = allocator, .ensembles = arr };
        },
        .first => {
            var opts = cfg.prep_opts;
            opts.assembly = .first;
            var arr = try allocator.alloc(prep.PreparedEnsemble, 1);
            errdefer allocator.free(arr);
            arr[0] = try prep.prepareMmcifEnsemble(allocator, text, opts);
            return .{ .allocator = allocator, .ensembles = arr };
        },
        .canonical => {
            var opts = cfg.prep_opts;
            opts.assembly = .canonical;
            var arr = try allocator.alloc(prep.PreparedEnsemble, 1);
            errdefer allocator.free(arr);
            arr[0] = try prep.prepareMmcifEnsemble(allocator, text, opts);
            return .{ .allocator = allocator, .ensembles = arr };
        },
        .by_id => |id| {
            var opts = cfg.prep_opts;
            opts.assembly = .{ .by_id = id };
            var arr = try allocator.alloc(prep.PreparedEnsemble, 1);
            errdefer allocator.free(arr);
            arr[0] = try prep.prepareMmcifEnsemble(allocator, text, opts);
            return .{ .allocator = allocator, .ensembles = arr };
        },
        .all => {
            const infos = try prep.listAssemblies(allocator, text);
            defer allocator.free(infos);
            if (infos.len == 0) {
                var opts = cfg.prep_opts;
                opts.assembly = .asymmetric_unit;
                var arr = try allocator.alloc(prep.PreparedEnsemble, 1);
                errdefer allocator.free(arr);
                arr[0] = try prep.prepareMmcifEnsemble(allocator, text, opts);
                return .{ .allocator = allocator, .ensembles = arr };
            }
            var list: std.ArrayListUnmanaged(prep.PreparedEnsemble) = .empty;
            errdefer {
                for (list.items) |*e| e.deinit();
                list.deinit(allocator);
            }
            try list.ensureTotalCapacity(allocator, infos.len);
            for (infos) |info| {
                var opts = cfg.prep_opts;
                opts.assembly = .{ .by_id = info.id };
                const prepared = try prep.prepareMmcifEnsemble(allocator, text, opts);
                list.appendAssumeCapacity(prepared);
            }
            return .{ .allocator = allocator, .ensembles = try list.toOwnedSlice(allocator) };
        },
    }
}

/// Write a single `PreparedAssembly` to `path` as plain mmCIF or gzip-compressed `.cif.gz`.
pub fn writeAssemblyFile(
    allocator: Allocator,
    io: std.Io,
    path: []const u8,
    asm_out: *const prep.PreparedAssembly,
    force_gzip: bool,
) !void {
    const use_gzip = force_gzip or compress.gzip.hasExtension(path);
    const file = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer file.close(io);

    if (use_gzip) {
        var plain: std.Io.Writer.Allocating = .init(allocator);
        defer plain.deinit();
        try prep.writeMmcif(&plain.writer, asm_out);
        const gz = try compress.gzip.compressSlice(allocator, plain.written(), .default);
        defer allocator.free(gz);
        var fbuf: [64 * 1024]u8 = undefined;
        var fw = file.writerStreaming(io, &fbuf);
        try fw.interface.writeAll(gz);
        try fw.interface.flush();
    } else {
        var fbuf: [64 * 1024]u8 = undefined;
        var fw = file.writerStreaming(io, &fbuf);
        try prep.writeMmcif(&fw.interface, asm_out);
        try fw.interface.flush();
    }
}

/// Write a `PreparedEnsemble` to `path` as a single multi-model mmCIF (or `.cif.gz`).
pub fn writeEnsembleFile(
    allocator: Allocator,
    io: std.Io,
    path: []const u8,
    ens: *const prep.PreparedEnsemble,
    force_gzip: bool,
) !void {
    const use_gzip = force_gzip or compress.gzip.hasExtension(path);
    const file = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer file.close(io);

    if (use_gzip) {
        var plain: std.Io.Writer.Allocating = .init(allocator);
        defer plain.deinit();
        try prep.writeEnsembleMmcif(&plain.writer, ens);
        const gz = try compress.gzip.compressSlice(allocator, plain.written(), .default);
        defer allocator.free(gz);
        var fbuf: [64 * 1024]u8 = undefined;
        var fw = file.writerStreaming(io, &fbuf);
        try fw.interface.writeAll(gz);
        try fw.interface.flush();
    } else {
        var fbuf: [64 * 1024]u8 = undefined;
        var fw = file.writerStreaming(io, &fbuf);
        try prep.writeEnsembleMmcif(&fw.interface, ens);
        try fw.interface.flush();
    }
}

/// Strip `.gz`/`.zst`/`.lz4` and `.cif`/`.mmcif` from a basename to get a clean file stem.
pub fn stemFromPath(path: []const u8) []const u8 {
    const base = std.fs.path.basename(path);
    const uncompressed = compress.stripExtension(base);
    if (std.ascii.endsWithIgnoreCase(uncompressed, ".mmcif")) {
        return uncompressed[0 .. uncompressed.len - 6];
    }
    if (std.ascii.endsWithIgnoreCase(uncompressed, ".cif")) {
        return uncompressed[0 .. uncompressed.len - 4];
    }
    return uncompressed;
}

/// Format an output mmCIF path inside `out_dir`.
/// When `conformer_label` is non-null (split layout), produces `<dir>/<stem>_asm<id>_<label>.cif[.gz]`.
pub fn formatOutputPath(
    allocator: Allocator,
    out_dir: []const u8,
    stem: []const u8,
    assembly_id: []const u8,
    conformer_label: ?[]const u8,
    gzip: bool,
) ![]u8 {
    const ext = if (gzip) ".cif.gz" else ".cif";
    const prefix = if (out_dir.len == 0 or std.mem.eql(u8, out_dir, "."))
        ""
    else
        std.mem.trimEnd(u8, out_dir, "/");

    if (conformer_label) |lbl| {
        if (prefix.len == 0) {
            return std.fmt.allocPrint(allocator, "{s}_asm{s}_{s}{s}", .{ stem, assembly_id, lbl, ext });
        }
        return std.fmt.allocPrint(allocator, "{s}/{s}_asm{s}_{s}{s}", .{ prefix, stem, assembly_id, lbl, ext });
    }
    if (prefix.len == 0) {
        return std.fmt.allocPrint(allocator, "{s}_asm{s}{s}", .{ stem, assembly_id, ext });
    }
    return std.fmt.allocPrint(allocator, "{s}/{s}_asm{s}{s}", .{ prefix, stem, assembly_id, ext });
}

/// Insert a conformer suffix before `.cif` / `.cif.gz` for single-file `-o foo.cif.gz --output-layout split`.
pub fn formatSplitFilePath(allocator: Allocator, base_path: []const u8, conformer_label: []const u8, force_gzip: bool) ![]u8 {
    const is_gz = force_gzip or compress.gzip.hasExtension(base_path);
    const without_gz = if (compress.gzip.hasExtension(base_path)) base_path[0 .. base_path.len - 3] else base_path;
    const stem = if (std.ascii.endsWithIgnoreCase(without_gz, ".mmcif"))
        without_gz[0 .. without_gz.len - 6]
    else if (std.ascii.endsWithIgnoreCase(without_gz, ".cif"))
        without_gz[0 .. without_gz.len - 4]
    else
        without_gz;
    const ext = if (is_gz) ".cif.gz" else ".cif";
    return std.fmt.allocPrint(allocator, "{s}_{s}{s}", .{ stem, conformer_label, ext });
}

test {
    _ = batch;
}

test "prepareBytes handles all-assemblies and altloc conformer expansion" {
    const alloc = std.testing.allocator;
    try std.testing.expectEqualStrings("6vxx", stemFromPath("/data/pdb/vx/6vxx.cif.gz"));
    try std.testing.expectEqualStrings("1crn", stemFromPath("1crn.mmcif.zst"));
    try std.testing.expectEqualStrings("4hhb", stemFromPath("4hhb.cif"));

    const sp = try formatSplitFilePath(alloc, "/tmp/1crn.cif.gz", "A", false);
    defer alloc.free(sp);
    try std.testing.expectEqualStrings("/tmp/1crn_A.cif.gz", sp);

    const sample =
        \\data_MULTI
        \\_entry.id MULTI
        \\#
        \\loop_
        \\_entity.id
        \\_entity.type
        \\1 polymer
        \\#
        \\loop_
        \\_struct_asym.id
        \\_struct_asym.entity_id
        \\A 1
        \\#
        \\loop_
        \\_pdbx_struct_assembly.id
        \\_pdbx_struct_assembly.details
        \\1 author_defined_assembly
        \\2 software_defined_assembly
        \\#
        \\loop_
        \\_pdbx_struct_assembly_gen.assembly_id
        \\_pdbx_struct_assembly_gen.oper_expression
        \\_pdbx_struct_assembly_gen.asym_id_list
        \\1 1 A
        \\2 '(1-2)' A
        \\#
        \\loop_
        \\_pdbx_struct_oper_list.id
        \\_pdbx_struct_oper_list.type
        \\_pdbx_struct_oper_list.name
        \\_pdbx_struct_oper_list.matrix[1][1]
        \\_pdbx_struct_oper_list.matrix[1][2]
        \\_pdbx_struct_oper_list.matrix[1][3]
        \\_pdbx_struct_oper_list.vector[1]
        \\_pdbx_struct_oper_list.matrix[2][1]
        \\_pdbx_struct_oper_list.matrix[2][2]
        \\_pdbx_struct_oper_list.matrix[2][3]
        \\_pdbx_struct_oper_list.vector[2]
        \\_pdbx_struct_oper_list.matrix[3][1]
        \\_pdbx_struct_oper_list.matrix[3][2]
        \\_pdbx_struct_oper_list.matrix[3][3]
        \\_pdbx_struct_oper_list.vector[3]
        \\1 'identity operation' 1_555 1 0 0 0 0 1 0 0 0 0 1 0
        \\2 'crystal symmetry' 2_555 -1 0 0 10 0 -1 0 0 0 0 1 0
        \\#
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_alt_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.occupancy
        \\_atom_site.B_iso_or_equiv
        \\_atom_site.auth_seq_id
        \\_atom_site.auth_asym_id
        \\_atom_site.pdbx_PDB_model_num
        \\ATOM 1 C CA . SER A 1 1.0 2.0 3.0 1.0 10.0 1 A 1
        \\ATOM 2 O OG A SER A 1 2.0 2.0 3.0 0.6 10.0 1 A 1
        \\ATOM 3 O OG B SER A 1 2.5 2.0 3.0 0.4 10.0 1 A 1
        \\#
        \\
    ;

    var res = try prepareBytes(alloc, sample, .{
        .assembly_mode = .all,
        .prep_opts = .{ .altloc_expand = .by_id },
    });
    defer res.deinit();
    try std.testing.expectEqual(@as(usize, 2), res.ensembles.len);
    try std.testing.expectEqual(@as(usize, 2), res.ensembles[0].conformers.len);
    try std.testing.expectEqual(@as(usize, 2), res.ensembles[0].conformers[0].atoms.len);
    try std.testing.expectEqual(@as(usize, 4), res.ensembles[1].conformers[1].atoms.len);
}
