const std = @import("std");
const build_options = @import("build_options");
const zprep = @import("zprep");
const commons = @import("zbiokit_commons");
const prep = commons.prep;
const compress = commons.io.compress;
const core = commons.core;
const jsonl = commons.io.jsonl;

const usage_text =
    \\zprep {s} — biological assembly expansion & mmCIF structure preparation
    \\
    \\USAGE:
    \\  zprep [OPTIONS] <input.cif[.gz|.zst|.lz4]>
    \\  zprep --batch <dir> [OPTIONS]
    \\
    \\SINGLE-FILE MODE:
    \\  Expands a biological assembly (or asymmetric unit), resolves altlocs,
    \\  applies cleaning filters, unifies covalently linked asym_ids into
    \\  `same_type_unit_id` / `covalent_unit_id`, and maps `_entity_poly_seq`
    \\  missing-residue spans.
    \\
    \\BATCH MODE:
    \\  Recursively processes a directory of mmCIF files in parallel with LPT
    \\  file-size scheduling and deterministic input-ordered JSONL output.
    \\
    \\OPTIONS:
    \\  -a, --assembly SPEC       first (default) | all | asym | <assembly_id>
    \\      --info                List available biological assemblies and exit
    \\  -o, --output PATH         Write prepared mmCIF (.cif or .cif.gz)
    \\      --summary PATH        Write JSON summary ('-' for stdout; default when no -o)
    \\      --altloc MODE         auto (default) | highest | all | none | <char>
    \\      --model N             Keep specific pdbx_PDB_model_num (default: 1)
    \\      --all-models          Keep all models instead of model 1 only
    \\      --remove-waters       Remove water entities/residues (HOH/DOD/WAT)
    \\      --remove-hydrogens    Remove hydrogen/deuterium atoms
    \\      --remove-aids         Remove common crystallization aids (retains metals)
    \\      --mse-to-met          Convert MSE -> MET (SE -> SD/S)
    \\      --merge-disulfides    Merge disulfide-linked chains into one covalent_unit_id
    \\      --no-dedup-sym        Disable symmetry-center non-polymer clash dedup
    \\      --clash-cutoff R      Symmetry clash cutoff in Angstrom (default: 0.75)
    \\
    \\BATCH OPTIONS:
    \\      --batch DIR           Process all mmCIF files recursively under DIR
    \\      --out-dir DIR         Output directory for prepared mmCIF files
    \\      --gzip                Write gzip-compressed .cif.gz outputs in batch mode
    \\      --summary-jsonl PATH  Write ordered JSONL summary ('-' for stdout)
    \\  -t, --threads N           Worker threads for batch mode (default: 0 = auto)
    \\      --fail-fast           Stop scheduling new files on first error
    \\
    \\  -h, --help                Show help
    \\  -V, --version             Show version
    \\
;

const CliConfig = struct {
    input_path: ?[]const u8 = null,
    batch_dir: ?[]const u8 = null,
    out_path: ?[]const u8 = null,
    out_dir: ?[]const u8 = null,
    summary_path: ?[]const u8 = null,
    summary_jsonl: ?[]const u8 = null,
    info_only: bool = false,
    gzip_output: bool = false,
    threads: usize = 0,
    fail_fast: bool = false,
    run: zprep.RunConfig = .{},
};

fn fail(comptime fmt: []const u8, args: anytype) noreturn {
    std.debug.print("Error: " ++ fmt ++ "\n", args);
    std.process.exit(2);
}

fn parseArgs(args: []const []const u8) CliConfig {
    var cfg: CliConfig = .{};
    var i: usize = 1;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        const nextVal = struct {
            fn get(list: []const []const u8, idx: *usize, flag: []const u8) []const u8 {
                idx.* += 1;
                if (idx.* >= list.len) fail("{s} requires a value", .{flag});
                return list[idx.*];
            }
        }.get;

        if (std.mem.eql(u8, a, "-h") or std.mem.eql(u8, a, "--help")) {
            std.debug.print(usage_text, .{build_options.version});
            std.process.exit(0);
        } else if (std.mem.eql(u8, a, "-V") or std.mem.eql(u8, a, "--version")) {
            var buf: [64]u8 = undefined;
            const line = std.fmt.bufPrint(&buf, "zprep {s}\n", .{build_options.version}) catch unreachable;
            writeStdoutSlice(line);
            std.process.exit(0);
        } else if (std.mem.eql(u8, a, "-a") or std.mem.eql(u8, a, "--assembly")) {
            const v = nextVal(args, &i, a);
            if (std.ascii.eqlIgnoreCase(v, "first")) {
                cfg.run.assembly_mode = .first;
            } else if (std.ascii.eqlIgnoreCase(v, "all")) {
                cfg.run.assembly_mode = .all;
            } else if (std.ascii.eqlIgnoreCase(v, "asym") or std.ascii.eqlIgnoreCase(v, "asymmetric")) {
                cfg.run.assembly_mode = .asymmetric_unit;
            } else {
                cfg.run.assembly_mode = .{ .by_id = v };
            }
        } else if (std.mem.eql(u8, a, "--info")) {
            cfg.info_only = true;
        } else if (std.mem.eql(u8, a, "-o") or std.mem.eql(u8, a, "--output")) {
            cfg.out_path = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--summary")) {
            cfg.summary_path = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--altloc")) {
            const v = nextVal(args, &i, a);
            if (std.ascii.eqlIgnoreCase(v, "auto")) {
                cfg.run.prep_opts.altloc_mode = .auto;
            } else if (std.ascii.eqlIgnoreCase(v, "highest") or std.ascii.eqlIgnoreCase(v, "highest-occupancy") or std.ascii.eqlIgnoreCase(v, "highest_occupancy")) {
                cfg.run.prep_opts.altloc_mode = .highest_occupancy;
            } else if (std.ascii.eqlIgnoreCase(v, "all")) {
                cfg.run.prep_opts.altloc_mode = .all;
            } else if (std.ascii.eqlIgnoreCase(v, "none")) {
                cfg.run.prep_opts.altloc_mode = .none;
            } else if (v.len == 1) {
                cfg.run.prep_opts.altloc_mode = .selected;
                cfg.run.prep_opts.altloc_id = v[0];
            } else {
                fail("--altloc: invalid mode '{s}' (expected auto|highest|all|none|<char>)", .{v});
            }
        } else if (std.mem.eql(u8, a, "--model")) {
            const v = nextVal(args, &i, a);
            cfg.run.prep_opts.model_num = std.fmt.parseInt(i32, v, 10) catch fail("--model: invalid integer '{s}'", .{v});
            cfg.run.prep_opts.first_model_only = false;
        } else if (std.mem.eql(u8, a, "--all-models")) {
            cfg.run.prep_opts.model_num = null;
            cfg.run.prep_opts.first_model_only = false;
        } else if (std.mem.eql(u8, a, "--remove-waters")) {
            cfg.run.prep_opts.remove_waters = true;
        } else if (std.mem.eql(u8, a, "--remove-hydrogens")) {
            cfg.run.prep_opts.remove_hydrogens = true;
        } else if (std.mem.eql(u8, a, "--remove-aids")) {
            cfg.run.prep_opts.remove_crystallization_aids = true;
        } else if (std.mem.eql(u8, a, "--mse-to-met")) {
            cfg.run.prep_opts.mse_to_met = true;
        } else if (std.mem.eql(u8, a, "--merge-disulfides")) {
            cfg.run.prep_opts.merge_disulfides = true;
        } else if (std.mem.eql(u8, a, "--no-dedup-sym")) {
            cfg.run.prep_opts.dedup_symmetry_ligands = false;
        } else if (std.mem.eql(u8, a, "--clash-cutoff")) {
            const v = nextVal(args, &i, a);
            cfg.run.prep_opts.symmetry_clash_cutoff = std.fmt.parseFloat(f64, v) catch fail("--clash-cutoff: invalid float '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--batch")) {
            cfg.batch_dir = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--out-dir")) {
            cfg.out_dir = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--gzip")) {
            cfg.gzip_output = true;
        } else if (std.mem.eql(u8, a, "--summary-jsonl")) {
            cfg.summary_jsonl = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "-t") or std.mem.eql(u8, a, "--threads")) {
            const v = nextVal(args, &i, a);
            cfg.threads = std.fmt.parseInt(usize, v, 10) catch fail("--threads: invalid integer '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--fail-fast")) {
            cfg.fail_fast = true;
        } else if (std.mem.startsWith(u8, a, "-")) {
            fail("unknown option: {s}", .{a});
        } else {
            if (cfg.input_path != null) fail("unexpected positional argument: {s}", .{a});
            cfg.input_path = a;
        }
    }

    if (cfg.batch_dir == null and cfg.input_path == null) {
        fail("provide an input mmCIF file or --batch <dir> (see --help)", .{});
    }
    if (cfg.batch_dir != null and cfg.input_path != null) {
        fail("cannot combine single input file with --batch", .{});
    }
    return cfg;
}

fn writeStdoutSlice(s: []const u8) void {
    const io = std.Io.Threaded.global_single_threaded.io();
    var buf: [4096]u8 = undefined;
    var w = std.Io.File.stdout().writer(io, &buf);
    w.interface.writeAll(s) catch std.process.exit(1);
    w.interface.flush() catch std.process.exit(1);
}

fn runInfo(allocator: std.mem.Allocator, io: std.Io, path: []const u8, max_bytes: usize) !void {
    const data = compress.readFileMaybeCompressed(allocator, io, path, max_bytes) catch |err| {
        fail("{s}: {s}", .{ path, @errorName(err) });
    };
    defer allocator.free(data);

    const infos = prep.listAssemblies(allocator, data) catch |err| {
        fail("{s}: {s}", .{ path, @errorName(err) });
    };
    defer allocator.free(infos);

    var out: std.Io.Writer.Allocating = .init(allocator);
    defer out.deinit();
    var jw = jsonl.JsonWriter.init(&out.writer);
    try jw.beginObject();
    try jw.fieldString("file", path);
    try jw.fieldKey("assemblies");
    try jw.beginArray();
    for (infos) |info| {
        try jw.beginObject();
        try jw.fieldString("id", info.id);
        try jw.fieldString("details", info.details);
        try jw.endObject();
    }
    try jw.endArray();
    try jw.endObject();
    try out.writer.writeByte('\n');

    var sbuf: [4096]u8 = undefined;
    var stdout = std.Io.File.stdout().writer(io, &sbuf);
    try stdout.interface.writeAll(out.written());
    try stdout.interface.flush();
}

pub fn main(init: std.process.Init) !void {
    const arena = init.arena.allocator();
    const gpa = init.gpa;
    const io = init.io;

    const args = try init.minimal.args.toSlice(arena);
    if (args.len < 2) {
        std.debug.print(usage_text, .{build_options.version});
        return;
    }
    const cfg = parseArgs(args);

    if (cfg.batch_dir) |bdir| {
        const t0 = std.Io.Clock.awake.now(io);
        const items = zprep.batch.collectInputFiles(gpa, io, bdir) catch |err| {
            fail("--batch {s}: {s}", .{ bdir, @errorName(err) });
        };
        defer zprep.batch.freeInputFiles(gpa, items);

        const bcfg: zprep.batch.BatchConfig = .{
            .run = cfg.run,
            .out_dir = cfg.out_dir,
            .gzip_output = cfg.gzip_output,
            .threads = cfg.threads,
            .fail_fast = cfg.fail_fast,
        };

        var stats: zprep.batch.BatchStats = undefined;
        if (cfg.summary_jsonl) |spath| {
            if (std.mem.eql(u8, spath, "-")) {
                var sbuf: [64 * 1024]u8 = undefined;
                var stdout = std.Io.File.stdout().writer(io, &sbuf);
                stats = try zprep.batch.runBatchFiles(gpa, io, items, bcfg, &stdout.interface);
                try stdout.interface.flush();
            } else {
                const f = std.Io.Dir.cwd().createFile(io, spath, .{}) catch |err| {
                    fail("{s}: {s}", .{ spath, @errorName(err) });
                };
                defer f.close(io);
                var fbuf: [64 * 1024]u8 = undefined;
                var fw = f.writerStreaming(io, &fbuf);
                stats = try zprep.batch.runBatchFiles(gpa, io, items, bcfg, &fw.interface);
                try fw.interface.flush();
            }
        } else if (cfg.out_dir == null) {
            // Default when no --out-dir: stream JSONL summary to stdout.
            var sbuf: [64 * 1024]u8 = undefined;
            var stdout = std.Io.File.stdout().writer(io, &sbuf);
            stats = try zprep.batch.runBatchFiles(gpa, io, items, bcfg, &stdout.interface);
            try stdout.interface.flush();
        } else {
            stats = try zprep.batch.runBatchFiles(gpa, io, items, bcfg, null);
        }

        const t1 = std.Io.Clock.awake.now(io);
        const elapsed_ms = @as(f64, @floatFromInt(t0.durationTo(t1).nanoseconds)) / 1e6;
        const rate = if (elapsed_ms > 0.0) (@as(f64, @floatFromInt(stats.succeeded)) * 1000.0 / elapsed_ms) else 0.0;
        std.debug.print(
            "zprep batch: {d}/{d} files ok ({d} failed, {d} skipped), {d} assemblies, {d} atoms in {d:.1} ms ({d:.1} struct/s)\n",
            .{ stats.succeeded, stats.total_files, stats.failed, stats.skipped, stats.total_assemblies, stats.total_atoms, elapsed_ms, rate },
        );
        if (stats.failed > 0) std.process.exit(1);
        return;
    }

    const input_path = cfg.input_path.?;
    if (cfg.info_only) {
        try runInfo(gpa, io, input_path, cfg.run.max_file_bytes);
        return;
    }

    var res = zprep.prepareFile(gpa, io, input_path, cfg.run) catch |err| {
        fail("{s}: {s}", .{ input_path, @errorName(err) });
    };
    defer res.deinit();

    // Write prepared mmCIF(s) if requested.
    if (cfg.out_path) |op| {
        if (res.assemblies.len == 1) {
            zprep.writeAssemblyFile(gpa, io, op, &res.assemblies[0], cfg.gzip_output) catch |err| {
                fail("{s}: {s}", .{ op, @errorName(err) });
            };
        } else {
            // Multiple assemblies (--assembly all): treat -o as output directory or stem prefix.
            const stem = zprep.stemFromPath(input_path);
            std.Io.Dir.cwd().createDirPath(io, op) catch {};
            for (res.assemblies) |*asm_out| {
                const path = try zprep.formatOutputPath(gpa, op, stem, asm_out.assembly_id, cfg.gzip_output);
                defer gpa.free(path);
                zprep.writeAssemblyFile(gpa, io, path, asm_out, cfg.gzip_output) catch |err| {
                    fail("{s}: {s}", .{ path, @errorName(err) });
                };
            }
        }
    }

    // Write summary JSON (default stdout when neither -o nor --summary is specified).
    const emit_summary = cfg.summary_path != null or cfg.out_path == null;
    if (emit_summary) {
        const spath = cfg.summary_path orelse "-";
        var aw: std.Io.Writer.Allocating = .init(gpa);
        defer aw.deinit();
        for (res.assemblies) |*asm_out| {
            try prep.writeSummaryJson(&aw.writer, asm_out);
            try aw.writer.writeByte('\n');
        }
        if (std.mem.eql(u8, spath, "-")) {
            var sbuf: [4096]u8 = undefined;
            var stdout = std.Io.File.stdout().writer(io, &sbuf);
            try stdout.interface.writeAll(aw.written());
            try stdout.interface.flush();
        } else {
            const f = std.Io.Dir.cwd().createFile(io, spath, .{}) catch |err| {
                fail("{s}: {s}", .{ spath, @errorName(err) });
            };
            defer f.close(io);
            var fbuf: [64 * 1024]u8 = undefined;
            var fw = f.writerStreaming(io, &fbuf);
            try fw.interface.writeAll(aw.written());
            try fw.interface.flush();
        }
    }
}

test "parseArgs parses core preparation and batch flags" {
    const argv = [_][]const u8{
        "zprep",
        "--assembly",
        "6",
        "--remove-waters",
        "--remove-hydrogens",
        "--remove-aids",
        "--mse-to-met",
        "--merge-disulfides",
        "--altloc",
        "highest",
        "-o",
        "out.cif.gz",
        "1bev.cif.gz",
    };
    const cfg = parseArgs(&argv);
    try std.testing.expectEqualStrings("1bev.cif.gz", cfg.input_path.?);
    try std.testing.expectEqualStrings("out.cif.gz", cfg.out_path.?);
    try std.testing.expectEqualStrings("6", cfg.run.assembly_mode.by_id);
    try std.testing.expect(cfg.run.prep_opts.remove_waters);
    try std.testing.expect(cfg.run.prep_opts.remove_hydrogens);
    try std.testing.expect(cfg.run.prep_opts.remove_crystallization_aids);
    try std.testing.expect(cfg.run.prep_opts.mse_to_met);
    try std.testing.expect(cfg.run.prep_opts.merge_disulfides);
    try std.testing.expectEqual(core.altloc.AltLocMode.highest_occupancy, cfg.run.prep_opts.altloc_mode);
}
