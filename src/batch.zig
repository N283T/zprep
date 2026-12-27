//! Parallel batch processor for directories of mmCIF structures using
//! `zbiokit-commons` `thread.runBatch` (LPT file-size scheduling) and
//! `thread.OrderedEmitter` (deterministic input-ordered JSONL summaries).

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const prep = commons.prep;
const compress = commons.io.compress;
const thread = commons.thread;
const jsonl = commons.io.jsonl;
const root = @import("root.zig");

pub const BatchConfig = struct {
    run: root.RunConfig = .{},
    out_dir: ?[]const u8 = null,
    gzip_output: bool = false,
    out_format: ?root.OutputFormat = null,
    skip_existing: bool = false,
    /// Shard outputs into PDB-style 2-character subdirectories (`<out-dir>/<stem[1..3]>/...`).
    shard_by_pdb: bool = false,
    /// Omit `_asm<id>` suffix in single-assembly multi-model mode (`<stem>.bcif.gz`),
    /// enabling O(1) path lookup and pre-parse `--skip-existing`.
    stem_filename: bool = false,
    threads: usize = 0,
    fail_fast: bool = false,

    pub fn resolvedFormat(self: BatchConfig) root.OutputFormat {
        if (self.out_format) |f| return f;
        return if (self.gzip_output) .cif_gz else .cif;
    }
};

pub const InputItem = struct {
    path: []const u8,
    size: u64,
};

pub const BatchStats = struct {
    total_files: usize,
    succeeded: usize,
    failed: usize,
    skipped: usize,
    fallback_asym_count: usize = 0,
    conformer_fallback_count: usize = 0,
    total_assemblies: usize,
    total_conformers: usize,
    total_atoms: usize,
};

pub fn isMmcifInputPath(path: []const u8) bool {
    const inner = compress.stripExtension(path);
    return std.ascii.endsWithIgnoreCase(inner, ".cif") or
        std.ascii.endsWithIgnoreCase(inner, ".mmcif");
}

/// Recursively collect mmCIF files under `dir_path`, sorted lexicographically by path
/// for deterministic ordering, along with file sizes for LPT scheduling.
pub fn collectInputFiles(allocator: Allocator, io: std.Io, dir_path: []const u8) ![]InputItem {
    var list: std.ArrayListUnmanaged(InputItem) = .empty;
    errdefer {
        for (list.items) |it| allocator.free(it.path);
        list.deinit(allocator);
    }

    var dir = try std.Io.Dir.cwd().openDir(io, dir_path, .{ .iterate = true });
    defer dir.close(io);

    var walker = try dir.walk(allocator);
    defer walker.deinit();

    const trimmed = std.mem.trimEnd(u8, dir_path, "/");
    while (try walker.next(io)) |entry| {
        if (entry.kind != .file and entry.kind != .sym_link) continue;
        if (!isMmcifInputPath(entry.basename)) continue;

        const full = if (trimmed.len == 0 or std.mem.eql(u8, trimmed, "."))
            try allocator.dupe(u8, entry.path)
        else
            try std.fmt.allocPrint(allocator, "{s}/{s}", .{ trimmed, entry.path });
        errdefer allocator.free(full);

        const st = std.Io.Dir.cwd().statFile(io, full, .{}) catch {
            try list.append(allocator, .{ .path = full, .size = 0 });
            continue;
        };
        try list.append(allocator, .{ .path = full, .size = st.size });
    }

    std.mem.sort(InputItem, list.items, {}, struct {
        fn lessThan(_: void, a: InputItem, b: InputItem) bool {
            return std.mem.lessThan(u8, a.path, b.path);
        }
    }.lessThan);

    return list.toOwnedSlice(allocator);
}

/// Read a newline-delimited manifest file of mmCIF paths (ignoring empty lines and `#` comments),
/// preserving manifest order and collecting file sizes for LPT scheduling.
pub fn collectManifestFiles(allocator: Allocator, io: std.Io, manifest_path: []const u8) ![]InputItem {
    const raw = try std.Io.Dir.cwd().readFileAlloc(io, manifest_path, allocator, std.Io.Limit.limited(128 * 1024 * 1024));
    defer allocator.free(raw);

    var list: std.ArrayListUnmanaged(InputItem) = .empty;
    errdefer {
        for (list.items) |it| allocator.free(it.path);
        list.deinit(allocator);
    }

    var it = std.mem.splitScalar(u8, raw, '\n');
    while (it.next()) |line_raw| {
        const line = std.mem.trim(u8, line_raw, " \t\r");
        if (line.len == 0 or line[0] == '#') continue;
        const dup = try allocator.dupe(u8, line);
        errdefer allocator.free(dup);
        const st = std.Io.Dir.cwd().statFile(io, dup, .{}) catch {
            try list.append(allocator, .{ .path = dup, .size = 0 });
            continue;
        };
        try list.append(allocator, .{ .path = dup, .size = st.size });
    }
    return list.toOwnedSlice(allocator);
}

pub fn freeInputFiles(allocator: Allocator, items: []InputItem) void {
    for (items) |it| allocator.free(it.path);
    allocator.free(items);
}

const ItemSummary = struct {
    assemblies: usize,
    conformers: usize,
    atoms: usize,
    fallback_asym: bool = false,
    conformer_fallback: bool = false,
    skipped_existing: bool = false,
};

fn fileExists(io: std.Io, path: []const u8) bool {
    _ = std.Io.Dir.cwd().statFile(io, path, .{}) catch return false;
    return true;
}

fn ensureParentDir(io: std.Io, path: []const u8) void {
    if (std.fs.path.dirname(path)) |dir| {
        if (dir.len > 0) std.Io.Dir.cwd().createDirPath(io, dir) catch {};
    }
}

fn appendSummaryJsonWithFallback(
    buf: *std.Io.Writer.Allocating,
    ens: *const prep.PreparedEnsemble,
    expanded_mode: bool,
    fallback_asym: bool,
    conformer_fallback: root.ConformerFallback,
    file_path: []const u8,
    out_path: ?[]const u8,
) !void {
    const start_len = buf.written().len;
    if (expanded_mode) {
        try prep.writeEnsembleSummaryJson(&buf.writer, ens);
    } else if (ens.conformers.len > 0) {
        try prep.writeSummaryJson(&buf.writer, &ens.conformers[0]);
    } else {
        return;
    }
    const written = buf.written();
    if (written.len > start_len and written[written.len - 1] == '}') {
        buf.shrinkRetainingCapacity(written.len - 1);
        var jw = jsonl.JsonWriter.init(&buf.writer);
        try buf.writer.writeAll(",\"file\":");
        try jw.writeString(file_path);
        if (out_path) |op| {
            try buf.writer.writeAll(",\"out_file\":");
            try jw.writeString(op);
        }
        try buf.writer.print(",\"fallback_asym\":{s},\"conformer_fallback\":\"{s}\"}}\n", .{
            if (fallback_asym) "true" else "false",
            conformer_fallback.name(),
        });
    } else {
        try buf.writer.writeByte('\n');
    }
}

/// Execute a parallel batch over `items`. If `summary_writer` is non-null, writes
/// one JSON line per prepared assembly/ensemble (or an error JSON line on failure)
/// strictly in lexicographical input order independent of thread count.
pub fn runBatchFiles(
    allocator: Allocator,
    io: std.Io,
    items: []const InputItem,
    cfg: BatchConfig,
    summary_writer: ?*std.Io.Writer,
) !BatchStats {
    if (cfg.out_dir) |od| {
        std.Io.Dir.cwd().createDirPath(io, od) catch {};
    }

    const weights = try allocator.alloc(u64, items.len);
    defer allocator.free(weights);
    for (items, weights) |it, *w| w.* = it.size;

    var emitter_storage: thread.OrderedEmitter = undefined;
    var emitter_ptr: ?*thread.OrderedEmitter = null;
    if (summary_writer) |sw| {
        emitter_storage = thread.OrderedEmitter.init(allocator, io, sw);
        emitter_ptr = &emitter_storage;
    }
    defer if (emitter_ptr) |em| em.deinit();

    const Ctx = struct {
        allocator: Allocator,
        io: std.Io,
        cfg: BatchConfig,
        emitter: ?*thread.OrderedEmitter,
    };
    const ctx: Ctx = .{
        .allocator = allocator,
        .io = io,
        .cfg = cfg,
        .emitter = emitter_ptr,
    };

    const worker = struct {
        fn run(c: Ctx, idx: usize, item: InputItem) anyerror!ItemSummary {
            const stem = root.stemFromPath(item.path);
            const fmt = c.cfg.resolvedFormat();

            // Fast pre-parse resume skip when deterministic stem output path already exists.
            if (c.cfg.skip_existing and c.cfg.stem_filename and c.cfg.run.assembly_mode != .all and c.cfg.run.output_layout == .multi_model) {
                if (c.cfg.out_dir) |od| {
                    const pre_path = try root.formatStemOutputPath(c.allocator, od, stem, fmt, c.cfg.shard_by_pdb);
                    defer c.allocator.free(pre_path);
                    if (fileExists(c.io, pre_path)) {
                        if (c.emitter) |em| {
                            var aw: std.Io.Writer.Allocating = .init(c.allocator);
                            defer aw.deinit();
                            var jw = jsonl.JsonWriter.init(&aw.writer);
                            try jw.beginObject();
                            try jw.fieldString("file", item.path);
                            try jw.fieldString("out_file", pre_path);
                            try jw.fieldBool("skipped_existing", true);
                            try jw.endObject();
                            try aw.writer.writeByte('\n');
                            try em.emit(idx, aw.written());
                        }
                        return .{ .assemblies = 0, .conformers = 0, .atoms = 0, .skipped_existing = true };
                    }
                }
            }

            var res = root.prepareFile(c.allocator, c.io, item.path, c.cfg.run) catch |err| {
                if (c.emitter) |em| {
                    var aw: std.Io.Writer.Allocating = .init(c.allocator);
                    defer aw.deinit();
                    var jw = jsonl.JsonWriter.init(&aw.writer);
                    try jw.beginObject();
                    try jw.fieldString("file", item.path);
                    try jw.fieldString("error", @errorName(err));
                    try jw.endObject();
                    try aw.writer.writeByte('\n');
                    try em.emit(idx, aw.written());
                }
                return err;
            };
            defer res.deinit();

            var total_conformers: usize = 0;
            var total_atoms: usize = 0;

            var json_buf: std.Io.Writer.Allocating = .init(c.allocator);
            defer json_buf.deinit();

            const expanded_mode = c.cfg.run.prep_opts.altloc_expand != .single or c.cfg.run.prep_opts.expand_models;
            const bcif_opts: root.bcif_export.EncodeOptions = .{
                .fallback_asym = res.fallback_asym,
                .conformer_fallback = res.conformer_fallback.name(),
            };

            for (res.ensembles) |*ens| {
                total_conformers += ens.conformers.len;
                for (ens.conformers) |conf| total_atoms += conf.atoms.len;

                var written_path: ?[]u8 = null;
                defer if (written_path) |wp| c.allocator.free(wp);

                if (c.cfg.out_dir) |od| {
                    if (c.cfg.run.output_layout == .split and ens.conformers.len > 1) {
                        for (ens.conformers) |*conf| {
                            const sub_dir = if (c.cfg.shard_by_pdb and stem.len >= 3)
                                try std.fmt.allocPrint(c.allocator, "{s}/{c}{c}", .{
                                    std.mem.trimEnd(u8, od, "/"),
                                    std.ascii.toLower(stem[1]),
                                    std.ascii.toLower(stem[2]),
                                })
                            else
                                try c.allocator.dupe(u8, od);
                            defer c.allocator.free(sub_dir);
                            const out_path = try root.formatOutputPathFmt(
                                c.allocator,
                                sub_dir,
                                stem,
                                conf.assembly_id,
                                conf.conformer_label,
                                fmt,
                            );
                            defer c.allocator.free(out_path);
                            if (!(c.cfg.skip_existing and fileExists(c.io, out_path))) {
                                ensureParentDir(c.io, out_path);
                                try root.writeAssemblyFileFmt(c.allocator, c.io, out_path, conf, fmt, bcif_opts);
                            }
                        }
                    } else if (ens.conformers.len > 0) {
                        const out_path = if (c.cfg.stem_filename and res.ensembles.len == 1)
                            try root.formatStemOutputPath(c.allocator, od, stem, fmt, c.cfg.shard_by_pdb)
                        else blk: {
                            const sub_dir = if (c.cfg.shard_by_pdb and stem.len >= 3)
                                try std.fmt.allocPrint(c.allocator, "{s}/{c}{c}", .{
                                    std.mem.trimEnd(u8, od, "/"),
                                    std.ascii.toLower(stem[1]),
                                    std.ascii.toLower(stem[2]),
                                })
                            else
                                try c.allocator.dupe(u8, od);
                            defer c.allocator.free(sub_dir);
                            break :blk try root.formatOutputPathFmt(
                                c.allocator,
                                sub_dir,
                                stem,
                                ens.conformers[0].assembly_id,
                                null,
                                fmt,
                            );
                        };
                        written_path = out_path;
                        if (!(c.cfg.skip_existing and fileExists(c.io, out_path))) {
                            ensureParentDir(c.io, out_path);
                            try root.writeEnsembleFileFmt(c.allocator, c.io, out_path, ens, fmt, bcif_opts);
                        }
                    }
                }

                if (c.emitter != null) {
                    try appendSummaryJsonWithFallback(
                        &json_buf,
                        ens,
                        expanded_mode,
                        res.fallback_asym,
                        res.conformer_fallback,
                        item.path,
                        written_path,
                    );
                }
            }

            if (c.emitter) |em| {
                try em.emit(idx, json_buf.written());
            }

            return .{
                .assemblies = res.ensembles.len,
                .conformers = total_conformers,
                .atoms = total_atoms,
                .fallback_asym = res.fallback_asym,
                .conformer_fallback = res.conformer_fallback != .none,
            };
        }
    }.run;

    var outcome = try thread.runBatch(
        InputItem,
        ItemSummary,
        allocator,
        items,
        weights,
        .{
            .n_threads = cfg.threads,
            .fail_fast = cfg.fail_fast,
        },
        ctx,
        worker,
    );
    defer outcome.deinit();

    var total_assemblies: usize = 0;
    var total_conformers: usize = 0;
    var total_atoms: usize = 0;
    var fallback_asym_count: usize = 0;
    var conformer_fallback_count: usize = 0;
    var skipped_existing_count: usize = 0;
    for (outcome.results) |maybe_s| {
        if (maybe_s) |s| {
            total_assemblies += s.assemblies;
            total_conformers += s.conformers;
            total_atoms += s.atoms;
            if (s.fallback_asym) fallback_asym_count += 1;
            if (s.conformer_fallback) conformer_fallback_count += 1;
            if (s.skipped_existing) skipped_existing_count += 1;
        }
    }

    return .{
        .total_files = items.len,
        .succeeded = outcome.succeeded - skipped_existing_count,
        .failed = outcome.failed,
        .skipped = outcome.skipped + skipped_existing_count,
        .fallback_asym_count = fallback_asym_count,
        .conformer_fallback_count = conformer_fallback_count,
        .total_assemblies = total_assemblies,
        .total_conformers = total_conformers,
        .total_atoms = total_atoms,
    };
}

test "isMmcifInputPath recognizes plain and compressed mmCIF extensions" {
    try std.testing.expect(isMmcifInputPath("4hhb.cif"));
    try std.testing.expect(isMmcifInputPath("4hhb.cif.gz"));
    try std.testing.expect(isMmcifInputPath("4hhb.mmcif.zst"));
    try std.testing.expect(isMmcifInputPath("4hhb.cif.lz4"));
    try std.testing.expect(!isMmcifInputPath("4hhb.pdb.gz"));
    try std.testing.expect(!isMmcifInputPath("notes.txt"));
}
