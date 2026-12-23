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
    threads: usize = 0,
    fail_fast: bool = false,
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

pub fn freeInputFiles(allocator: Allocator, items: []InputItem) void {
    for (items) |it| allocator.free(it.path);
    allocator.free(items);
}

const ItemSummary = struct {
    assemblies: usize,
    conformers: usize,
    atoms: usize,
};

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

            const stem = root.stemFromPath(item.path);
            var total_conformers: usize = 0;
            var total_atoms: usize = 0;

            var json_buf: std.Io.Writer.Allocating = .init(c.allocator);
            defer json_buf.deinit();

            const expanded_mode = c.cfg.run.prep_opts.altloc_expand != .single or c.cfg.run.prep_opts.expand_models;

            for (res.ensembles) |*ens| {
                total_conformers += ens.conformers.len;
                for (ens.conformers) |conf| total_atoms += conf.atoms.len;

                if (c.cfg.out_dir) |od| {
                    if (c.cfg.run.output_layout == .split and ens.conformers.len > 1) {
                        for (ens.conformers) |*conf| {
                            const out_path = try root.formatOutputPath(
                                c.allocator,
                                od,
                                stem,
                                conf.assembly_id,
                                conf.conformer_label,
                                c.cfg.gzip_output,
                            );
                            defer c.allocator.free(out_path);
                            try root.writeAssemblyFile(c.allocator, c.io, out_path, conf, c.cfg.gzip_output);
                        }
                    } else if (ens.conformers.len > 0) {
                        const out_path = try root.formatOutputPath(
                            c.allocator,
                            od,
                            stem,
                            ens.conformers[0].assembly_id,
                            null,
                            c.cfg.gzip_output,
                        );
                        defer c.allocator.free(out_path);
                        try root.writeEnsembleFile(c.allocator, c.io, out_path, ens, c.cfg.gzip_output);
                    }
                }

                if (c.emitter != null) {
                    if (expanded_mode) {
                        try prep.writeEnsembleSummaryJson(&json_buf.writer, ens);
                        try json_buf.writer.writeByte('\n');
                    } else if (ens.conformers.len > 0) {
                        try prep.writeSummaryJson(&json_buf.writer, &ens.conformers[0]);
                        try json_buf.writer.writeByte('\n');
                    }
                }
            }

            if (c.emitter) |em| {
                try em.emit(idx, json_buf.written());
            }

            return .{
                .assemblies = res.ensembles.len,
                .conformers = total_conformers,
                .atoms = total_atoms,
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
    for (outcome.results) |maybe_s| {
        if (maybe_s) |s| {
            total_assemblies += s.assemblies;
            total_conformers += s.conformers;
            total_atoms += s.atoms;
        }
    }

    return .{
        .total_files = items.len,
        .succeeded = outcome.succeeded,
        .failed = outcome.failed,
        .skipped = outcome.skipped,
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
