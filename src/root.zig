//! zprep — biological assembly expansion, structure cleaning, covalent unit
//! unification, and missing-residue sequence mapping for mmCIF structures.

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
    all,
    by_id: []const u8,
};

pub const RunConfig = struct {
    assembly_mode: AssemblyMode = .first,
    prep_opts: prep.PrepOptions = .{},
    max_file_bytes: usize = 512 * 1024 * 1024,
};

pub const PreparedFileResult = struct {
    allocator: Allocator,
    assemblies: []prep.PreparedAssembly,

    pub fn deinit(self: *PreparedFileResult) void {
        for (self.assemblies) |*a| a.deinit();
        self.allocator.free(self.assemblies);
        self.* = undefined;
    }
};

/// Prepare one or all biological assemblies from an in-memory mmCIF slice
/// (raw or gzip/zstd/lz4 compressed).
pub fn prepareBytes(allocator: Allocator, raw_bytes: []const u8, cfg: RunConfig) !PreparedFileResult {
    const decompressed = try compress.decompressMaybeSlice(allocator, raw_bytes, cfg.max_file_bytes);
    defer allocator.free(decompressed);
    return prepareMmcifText(allocator, decompressed, cfg);
}

/// Read a file from disk (raw or `.gz`/`.zst`/`.lz4`) and prepare requested assemblies.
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
            var arr = try allocator.alloc(prep.PreparedAssembly, 1);
            errdefer allocator.free(arr);
            arr[0] = try prep.prepareMmcif(allocator, text, opts);
            return .{ .allocator = allocator, .assemblies = arr };
        },
        .first => {
            var opts = cfg.prep_opts;
            opts.assembly = .first;
            var arr = try allocator.alloc(prep.PreparedAssembly, 1);
            errdefer allocator.free(arr);
            arr[0] = try prep.prepareMmcif(allocator, text, opts);
            return .{ .allocator = allocator, .assemblies = arr };
        },
        .by_id => |id| {
            var opts = cfg.prep_opts;
            opts.assembly = .{ .by_id = id };
            var arr = try allocator.alloc(prep.PreparedAssembly, 1);
            errdefer allocator.free(arr);
            arr[0] = try prep.prepareMmcif(allocator, text, opts);
            return .{ .allocator = allocator, .assemblies = arr };
        },
        .all => {
            const infos = try prep.listAssemblies(allocator, text);
            defer allocator.free(infos);
            if (infos.len == 0) {
                var opts = cfg.prep_opts;
                opts.assembly = .asymmetric_unit;
                var arr = try allocator.alloc(prep.PreparedAssembly, 1);
                errdefer allocator.free(arr);
                arr[0] = try prep.prepareMmcif(allocator, text, opts);
                return .{ .allocator = allocator, .assemblies = arr };
            }
            var list: std.ArrayListUnmanaged(prep.PreparedAssembly) = .empty;
            errdefer {
                for (list.items) |*a| a.deinit();
                list.deinit(allocator);
            }
            try list.ensureTotalCapacity(allocator, infos.len);
            for (infos) |info| {
                var opts = cfg.prep_opts;
                opts.assembly = .{ .by_id = info.id };
                const prepared = try prep.prepareMmcif(allocator, text, opts);
                list.appendAssumeCapacity(prepared);
            }
            return .{ .allocator = allocator, .assemblies = try list.toOwnedSlice(allocator) };
        },
    }
}

/// Write a `PreparedAssembly` to `path` as plain mmCIF or gzip-compressed `.cif.gz`.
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

/// Build an output filename for a given assembly:
/// - If `single_target` is true and `out_path` ends with `.cif` or `.cif.gz`, returns `out_path` as-is.
/// - Otherwise produces `<dir>/<stem>_asm<assembly_id>.cif[.gz]`.
pub fn formatOutputPath(
    allocator: Allocator,
    out_dir: []const u8,
    stem: []const u8,
    assembly_id: []const u8,
    gzip: bool,
) ![]u8 {
    const ext = if (gzip) ".cif.gz" else ".cif";
    if (out_dir.len == 0 or std.mem.eql(u8, out_dir, ".")) {
        return std.fmt.allocPrint(allocator, "{s}_asm{s}{s}", .{ stem, assembly_id, ext });
    }
    const trimmed = std.mem.trimEnd(u8, out_dir, "/");
    return std.fmt.allocPrint(allocator, "{s}/{s}_asm{s}{s}", .{ trimmed, stem, assembly_id, ext });
}

test {
    _ = batch;
}

test "prepareBytes handles all-assemblies expansion and stem extraction" {
    const alloc = std.testing.allocator;
    try std.testing.expectEqualStrings("6vxx", stemFromPath("/data/pdb/vx/6vxx.cif.gz"));
    try std.testing.expectEqualStrings("1crn", stemFromPath("1crn.mmcif.zst"));
    try std.testing.expectEqualStrings("4hhb", stemFromPath("4hhb.cif"));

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
        \\ATOM 1 C CA . ALA A 1 1.0 2.0 3.0 1.0 10.0 1 A 1
        \\#
        \\
    ;

    var res = try prepareBytes(alloc, sample, .{ .assembly_mode = .all });
    defer res.deinit();
    try std.testing.expectEqual(@as(usize, 2), res.assemblies.len);
    try std.testing.expectEqual(@as(usize, 1), res.assemblies[0].atoms.len);
    try std.testing.expectEqual(@as(usize, 2), res.assemblies[1].atoms.len);
}
