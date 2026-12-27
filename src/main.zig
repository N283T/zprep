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
    \\  Expands a biological assembly (or asymmetric unit), resolves or enumerates
    \\  altloc conformers, applies cleaning filters, unifies covalently linked
    \\  asym_ids into `same_type_unit_id` / `covalent_unit_id`, and maps
    \\  `_entity_poly_seq` missing-residue spans.
    \\
    \\BATCH MODE:
    \\  Recursively processes a directory of mmCIF files in parallel with LPT
    \\  file-size scheduling and deterministic input-ordered JSONL output.
    \\
    \\OPTIONS:
    \\  -a, --assembly SPEC       first (default) | canonical | all | asym | <assembly_id>
    \\      --info                List available biological assemblies and exit
    \\  -o, --output PATH         Write prepared structure (.cif, .cif.gz, .bcif, or .bcif.gz)
    \\      --bcif                Force BinaryCIF 0.3.0 output (combine with --gzip for .bcif.gz)
    \\      --out-format FMT      Output format: cif | cif.gz | bcif | bcif.gz
    \\      --summary PATH        Write JSON summary ('-' for stdout; default when no -o)
    \\      --altloc MODE         auto (default) | highest | all | none | <char>
    \\      --altloc-expand MODE  single (default) | by-id | cartesian
    \\      --max-conformers N    Cap conformers/models emitted (default: 64)
    \\      --output-layout MODE  multi-model (default) | split
    \\      --prune-clashes       Prune sterically clashing altloc/hetero combinations
    \\      --altloc-clash-cutoff R  Heavy-atom clash cutoff in Angstrom (default: 1.6)
    \\      --no-resolve-hetero   Disable spatial grouping of overlapping non-polymer molecules
    \\      --hetero-overlap-cutoff R  Heavy-atom overlap cutoff in Angstrom (default: 1.5)
    \\      --no-normalize-microhet  Keep original shared backbone comp_id at microheterogeneity sites
    \\      --model N             Keep specific pdbx_PDB_model_num (default: 1)
    \\      --all-models          Keep all models merged into one structure
    \\      --expand-models       Expand each NMR/multi-model entry as a separate conformer
    \\      --remove-waters       Remove water entities/residues (HOH/DOD/WAT)
    \\      --remove-hydrogens    Remove hydrogen/deuterium atoms
    \\      --remove-zero-occ     Remove atoms with occupancy <= 0.0
    \\      --remove-aids         Remove common crystallization aids (retains metals)
    \\      --mse-to-met          Convert MSE -> MET (SE -> SD/S)
    \\      --normalize-mod-residues  Convert _pdbx_struct_mod_residue entries to standard parent_comp_id
    \\      --merge-disulfides    Merge disulfide-linked chains into one covalent_unit_id
    \\      --no-dedup-sym        Disable symmetry-center non-polymer clash dedup
    \\      --no-dedup-waters     Disable symmetry-axis water deduplication
    \\      --no-dedup-deuterium  Disable neutron H/D isotope deduplication (0.3 A)
    \\      --clash-cutoff R      Symmetry clash cutoff in Angstrom (default: 0.75)
    \\      --check-assembly-clashes  Count inter-subunit heavy-atom clashes in expanded assembly
    \\      --max-atoms N         Fail fast with AssemblyTooLarge if expanded atoms > N
    \\      --max-subunits N      Fail fast with AssemblyTooLarge if expanded subunits > N
    \\      --max-file-mb N       Max decompressed input size in MiB (default: 2048)
    \\      --fallback-asym       On AssemblyTooLarge, fall back cleanly to asymmetric unit
    \\
    \\BATCH OPTIONS:
    \\      --batch DIR           Process all mmCIF files recursively under DIR
    \\      --manifest FILE       Process mmCIF file paths listed one per line in FILE
    \\      --out-dir DIR         Output directory for prepared files
    \\      --gzip                Write gzip-compressed outputs (.cif.gz or .bcif.gz)
    \\      --shard-by-pdb        Shard batch outputs into 2-char PDB subdirs (<out-dir>/hh/...)
    \\      --stem-filename       Use <stem><ext> without _asm<id> (enables fast pre-parse --skip-existing)
    \\      --skip-existing       Skip outputs that already exist on disk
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
    manifest_path: ?[]const u8 = null,
    out_path: ?[]const u8 = null,
    out_dir: ?[]const u8 = null,
    summary_path: ?[]const u8 = null,
    summary_jsonl: ?[]const u8 = null,
    info_only: bool = false,
    gzip_output: bool = false,
    bcif_output: bool = false,
    out_format: ?zprep.OutputFormat = null,
    skip_existing: bool = false,
    shard_by_pdb: bool = false,
    stem_filename: bool = false,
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
            } else if (std.ascii.eqlIgnoreCase(v, "canonical") or std.ascii.eqlIgnoreCase(v, "best")) {
                cfg.run.assembly_mode = .canonical;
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
        } else if (std.mem.eql(u8, a, "--altloc-expand")) {
            const v = nextVal(args, &i, a);
            if (std.ascii.eqlIgnoreCase(v, "single")) {
                cfg.run.prep_opts.altloc_expand = .single;
            } else if (std.ascii.eqlIgnoreCase(v, "by-id") or std.ascii.eqlIgnoreCase(v, "by_id") or std.ascii.eqlIgnoreCase(v, "id")) {
                cfg.run.prep_opts.altloc_expand = .by_id;
            } else if (std.ascii.eqlIgnoreCase(v, "cartesian") or std.ascii.eqlIgnoreCase(v, "all-combinations")) {
                cfg.run.prep_opts.altloc_expand = .cartesian;
            } else {
                fail("--altloc-expand: invalid mode '{s}' (expected single|by-id|cartesian)", .{v});
            }
        } else if (std.mem.eql(u8, a, "--max-conformers")) {
            const v = nextVal(args, &i, a);
            cfg.run.prep_opts.max_conformers = std.fmt.parseInt(usize, v, 10) catch fail("--max-conformers: invalid integer '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--output-layout")) {
            const v = nextVal(args, &i, a);
            if (std.ascii.eqlIgnoreCase(v, "multi-model") or std.ascii.eqlIgnoreCase(v, "multi_model") or std.ascii.eqlIgnoreCase(v, "multimodel")) {
                cfg.run.output_layout = .multi_model;
            } else if (std.ascii.eqlIgnoreCase(v, "split")) {
                cfg.run.output_layout = .split;
            } else {
                fail("--output-layout: invalid mode '{s}' (expected multi-model|split)", .{v});
            }
        } else if (std.mem.eql(u8, a, "--prune-clashes")) {
            cfg.run.prep_opts.prune_clashes = true;
        } else if (std.mem.eql(u8, a, "--altloc-clash-cutoff")) {
            const v = nextVal(args, &i, a);
            cfg.run.prep_opts.altloc_clash_cutoff = std.fmt.parseFloat(f64, v) catch fail("--altloc-clash-cutoff: invalid float '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--no-resolve-hetero")) {
            cfg.run.prep_opts.resolve_hetero_overlaps = false;
        } else if (std.mem.eql(u8, a, "--hetero-overlap-cutoff")) {
            const v = nextVal(args, &i, a);
            cfg.run.prep_opts.hetero_overlap_cutoff = std.fmt.parseFloat(f64, v) catch fail("--hetero-overlap-cutoff: invalid float '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--no-normalize-microhet")) {
            cfg.run.prep_opts.normalize_microheterogeneity = false;
        } else if (std.mem.eql(u8, a, "--model")) {
            const v = nextVal(args, &i, a);
            cfg.run.prep_opts.model_num = std.fmt.parseInt(i32, v, 10) catch fail("--model: invalid integer '{s}'", .{v});
            cfg.run.prep_opts.first_model_only = false;
        } else if (std.mem.eql(u8, a, "--all-models")) {
            cfg.run.prep_opts.model_num = null;
            cfg.run.prep_opts.first_model_only = false;
        } else if (std.mem.eql(u8, a, "--expand-models")) {
            cfg.run.prep_opts.expand_models = true;
            cfg.run.prep_opts.model_num = null;
            cfg.run.prep_opts.first_model_only = false;
        } else if (std.mem.eql(u8, a, "--remove-waters")) {
            cfg.run.prep_opts.remove_waters = true;
        } else if (std.mem.eql(u8, a, "--remove-hydrogens")) {
            cfg.run.prep_opts.remove_hydrogens = true;
        } else if (std.mem.eql(u8, a, "--remove-zero-occ")) {
            cfg.run.prep_opts.remove_zero_occupancy = true;
        } else if (std.mem.eql(u8, a, "--remove-aids")) {
            cfg.run.prep_opts.remove_crystallization_aids = true;
        } else if (std.mem.eql(u8, a, "--mse-to-met")) {
            cfg.run.prep_opts.mse_to_met = true;
        } else if (std.mem.eql(u8, a, "--normalize-mod-residues")) {
            cfg.run.prep_opts.normalize_mod_residues = true;
        } else if (std.mem.eql(u8, a, "--merge-disulfides")) {
            cfg.run.prep_opts.merge_disulfides = true;
        } else if (std.mem.eql(u8, a, "--no-dedup-sym")) {
            cfg.run.prep_opts.dedup_symmetry_ligands = false;
        } else if (std.mem.eql(u8, a, "--no-dedup-waters")) {
            cfg.run.prep_opts.dedup_symmetry_waters = false;
        } else if (std.mem.eql(u8, a, "--no-dedup-deuterium")) {
            cfg.run.prep_opts.dedup_deuterium = false;
        } else if (std.mem.eql(u8, a, "--clash-cutoff")) {
            const v = nextVal(args, &i, a);
            cfg.run.prep_opts.symmetry_clash_cutoff = std.fmt.parseFloat(f64, v) catch fail("--clash-cutoff: invalid float '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--check-assembly-clashes")) {
            cfg.run.prep_opts.check_assembly_clashes = true;
        } else if (std.mem.eql(u8, a, "--max-atoms")) {
            const v = nextVal(args, &i, a);
            cfg.run.prep_opts.max_atoms = std.fmt.parseInt(usize, v, 10) catch fail("--max-atoms: invalid integer '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--max-subunits")) {
            const v = nextVal(args, &i, a);
            cfg.run.prep_opts.max_subunits = std.fmt.parseInt(usize, v, 10) catch fail("--max-subunits: invalid integer '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--max-file-mb")) {
            const v = nextVal(args, &i, a);
            const mb = std.fmt.parseInt(usize, v, 10) catch fail("--max-file-mb: invalid integer '{s}'", .{v});
            if (mb == 0) fail("--max-file-mb: must be >= 1", .{});
            cfg.run.max_file_bytes = std.math.mul(usize, mb, 1024 * 1024) catch fail("--max-file-mb: value overflow '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--fallback-asym")) {
            cfg.run.fallback_asym_on_too_large = true;
        } else if (std.mem.eql(u8, a, "--batch")) {
            cfg.batch_dir = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--manifest")) {
            cfg.manifest_path = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--out-dir")) {
            cfg.out_dir = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--gzip")) {
            cfg.gzip_output = true;
        } else if (std.mem.eql(u8, a, "--bcif")) {
            cfg.bcif_output = true;
        } else if (std.mem.eql(u8, a, "--out-format")) {
            const v = nextVal(args, &i, a);
            cfg.out_format = zprep.OutputFormat.parse(v) orelse fail("--out-format: invalid format '{s}' (expected cif|cif.gz|bcif|bcif.gz)", .{v});
        } else if (std.mem.eql(u8, a, "--skip-existing")) {
            cfg.skip_existing = true;
        } else if (std.mem.eql(u8, a, "--shard-by-pdb")) {
            cfg.shard_by_pdb = true;
        } else if (std.mem.eql(u8, a, "--stem-filename")) {
            cfg.stem_filename = true;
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

    const is_batch = cfg.batch_dir != null or cfg.manifest_path != null;
    if (!is_batch and cfg.input_path == null) {
        fail("provide an input mmCIF file, --batch <dir>, or --manifest <file> (see --help)", .{});
    }
    if (is_batch and cfg.input_path != null) {
        fail("cannot combine single input file with --batch/--manifest", .{});
    }
    if (cfg.batch_dir != null and cfg.manifest_path != null) {
        fail("cannot combine --batch and --manifest", .{});
    }
    return cfg;
}

fn resolveBatchFormat(cfg: CliConfig) zprep.OutputFormat {
    if (cfg.out_format) |f| return f;
    if (cfg.bcif_output) return if (cfg.gzip_output) .bcif_gz else .bcif;
    return if (cfg.gzip_output) .cif_gz else .cif;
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

    if (cfg.batch_dir != null or cfg.manifest_path != null) {
        const t0 = std.Io.Clock.awake.now(io);
        const items = if (cfg.batch_dir) |bdir|
            zprep.batch.collectInputFiles(gpa, io, bdir) catch |err| {
                fail("--batch {s}: {s}", .{ bdir, @errorName(err) });
            }
        else
            zprep.batch.collectManifestFiles(gpa, io, cfg.manifest_path.?) catch |err| {
                fail("--manifest {s}: {s}", .{ cfg.manifest_path.?, @errorName(err) });
            };
        defer zprep.batch.freeInputFiles(gpa, items);

        const bcfg: zprep.batch.BatchConfig = .{
            .run = cfg.run,
            .out_dir = cfg.out_dir,
            .gzip_output = cfg.gzip_output,
            .out_format = resolveBatchFormat(cfg),
            .skip_existing = cfg.skip_existing,
            .shard_by_pdb = cfg.shard_by_pdb,
            .stem_filename = cfg.stem_filename,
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
                if (std.fs.path.dirname(spath)) |pdir| {
                    if (pdir.len > 0) std.Io.Dir.cwd().createDirPath(io, pdir) catch {};
                }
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
            "zprep batch: {d}/{d} files ok ({d} failed, {d} skipped, {d} fallback_asym, {d} conf_fallback), {d} assemblies, {d} conformers, {d} atoms in {d:.1} ms ({d:.1} struct/s)\n",
            .{ stats.succeeded, stats.total_files, stats.failed, stats.skipped, stats.fallback_asym_count, stats.conformer_fallback_count, stats.total_assemblies, stats.total_conformers, stats.total_atoms, elapsed_ms, rate },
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

    // Write prepared structure(s) if requested.
    const bcif_opts: zprep.bcif_export.EncodeOptions = .{
        .fallback_asym = res.fallback_asym,
        .conformer_fallback = res.conformer_fallback.name(),
    };
    if (cfg.out_path) |op| {
        if (res.ensembles.len == 1) {
            const ens = &res.ensembles[0];
            const fmt = cfg.out_format orelse zprep.OutputFormat.fromPath(op, cfg.bcif_output, cfg.gzip_output);
            if (cfg.run.output_layout == .split and ens.conformers.len > 1) {
                for (ens.conformers) |*conf| {
                    const spath = try zprep.formatSplitFilePathFmt(gpa, op, conf.conformer_label, fmt);
                    defer gpa.free(spath);
                    zprep.writeAssemblyFileFmt(gpa, io, spath, conf, fmt, bcif_opts) catch |err| {
                        fail("{s}: {s}", .{ spath, @errorName(err) });
                    };
                }
            } else {
                zprep.writeEnsembleFileFmt(gpa, io, op, ens, fmt, bcif_opts) catch |err| {
                    fail("{s}: {s}", .{ op, @errorName(err) });
                };
            }
        } else {
            // Multiple assemblies (--assembly all): treat -o as output directory.
            const stem = zprep.stemFromPath(input_path);
            const fmt = resolveBatchFormat(cfg);
            std.Io.Dir.cwd().createDirPath(io, op) catch {};
            for (res.ensembles) |*ens| {
                if (cfg.run.output_layout == .split and ens.conformers.len > 1) {
                    for (ens.conformers) |*conf| {
                        const path = try zprep.formatOutputPathFmt(gpa, op, stem, conf.assembly_id, conf.conformer_label, fmt);
                        defer gpa.free(path);
                        zprep.writeAssemblyFileFmt(gpa, io, path, conf, fmt, bcif_opts) catch |err| {
                            fail("{s}: {s}", .{ path, @errorName(err) });
                        };
                    }
                } else if (ens.conformers.len > 0) {
                    const path = try zprep.formatOutputPathFmt(gpa, op, stem, ens.conformers[0].assembly_id, null, fmt);
                    defer gpa.free(path);
                    zprep.writeEnsembleFileFmt(gpa, io, path, ens, fmt, bcif_opts) catch |err| {
                        fail("{s}: {s}", .{ path, @errorName(err) });
                    };
                }
            }
        }
    }

    // Write summary JSON (default stdout when neither -o nor --summary is specified).
    const emit_summary = cfg.summary_path != null or cfg.out_path == null;
    if (emit_summary) {
        const spath = cfg.summary_path orelse "-";
        const expanded_mode = cfg.run.prep_opts.altloc_expand != .single or cfg.run.prep_opts.expand_models;
        var aw: std.Io.Writer.Allocating = .init(gpa);
        defer aw.deinit();
        for (res.ensembles) |*ens| {
            if (expanded_mode) {
                try prep.writeEnsembleSummaryJson(&aw.writer, ens);
                try aw.writer.writeByte('\n');
            } else if (ens.conformers.len > 0) {
                try prep.writeSummaryJson(&aw.writer, &ens.conformers[0]);
                try aw.writer.writeByte('\n');
            }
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

test "parseArgs parses altloc expansion and batch flags" {
    const argv = [_][]const u8{
        "zprep",
        "--assembly",
        "6",
        "--altloc",
        "highest",
        "--altloc-expand",
        "cartesian",
        "--max-conformers",
        "32",
        "--output-layout",
        "split",
        "--prune-clashes",
        "--altloc-clash-cutoff",
        "1.8",
        "--hetero-overlap-cutoff",
        "1.4",
        "--remove-waters",
        "--remove-hydrogens",
        "--remove-aids",
        "--mse-to-met",
        "--merge-disulfides",
        "--max-file-mb",
        "4096",
        "-o",
        "out.cif.gz",
        "1bev.cif.gz",
    };
    const cfg = parseArgs(&argv);
    try std.testing.expectEqualStrings("1bev.cif.gz", cfg.input_path.?);
    try std.testing.expectEqualStrings("out.cif.gz", cfg.out_path.?);
    try std.testing.expectEqualStrings("6", cfg.run.assembly_mode.by_id);
    try std.testing.expectEqual(core.altloc.AltLocMode.highest_occupancy, cfg.run.prep_opts.altloc_mode);
    try std.testing.expectEqual(prep.ExpandMode.cartesian, cfg.run.prep_opts.altloc_expand);
    try std.testing.expectEqual(@as(usize, 32), cfg.run.prep_opts.max_conformers);
    try std.testing.expectEqual(zprep.OutputLayout.split, cfg.run.output_layout);
    try std.testing.expect(cfg.run.prep_opts.prune_clashes);
    try std.testing.expectApproxEqAbs(@as(f64, 1.8), cfg.run.prep_opts.altloc_clash_cutoff, 1e-9);
    try std.testing.expectApproxEqAbs(@as(f64, 1.4), cfg.run.prep_opts.hetero_overlap_cutoff, 1e-9);
    try std.testing.expect(cfg.run.prep_opts.remove_waters);
    try std.testing.expect(cfg.run.prep_opts.remove_hydrogens);
    try std.testing.expect(cfg.run.prep_opts.remove_crystallization_aids);
    try std.testing.expect(cfg.run.prep_opts.mse_to_met);
    try std.testing.expect(cfg.run.prep_opts.merge_disulfides);
    try std.testing.expectEqual(@as(usize, 4096 * 1024 * 1024), cfg.run.max_file_bytes);
}
