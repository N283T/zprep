//! BinaryCIF 0.3.0 direct encoder for prepared biological assemblies and
//! multi-model altloc/NMR conformer ensembles.
//!
//! Encodes standard mmCIF categories (`_entry`, `_exptl`, `_entity`,
//! `_entity_poly`, `_entity_poly_seq`, `_pdbx_struct_mod_residue`,
//! `_struct_conn`, `_atom_site`) alongside self-describing ZBioKit categories
//! (`_zbiokit_prep`, `_zbiokit_conformer`, `_zbiokit_subunit`,
//! `_zbiokit_missing_span`) directly into a schema-free `bcif.Document`
//! without an intermediate mmCIF text round-trip.

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const prep = commons.prep;
const bcif = commons.io.bcif;

pub const EncodeOptions = struct {
    fallback_asym: bool = false,
    conformer_fallback: []const u8 = "none",
};

fn valPresent(text: []const u8) bcif.Value {
    return .{ .text = text, .kind = .present };
}

fn valNa() bcif.Value {
    return .{ .text = ".", .kind = .not_applicable };
}

fn valUnknown() bcif.Value {
    return .{ .text = "?", .kind = .unknown };
}

const ascii_chars: [128][1]u8 = blk: {
    var table: [128][1]u8 = undefined;
    for (0..128) |ch| table[ch] = .{@intCast(ch)};
    break :blk table;
};

fn sanitizeUtf8(arena: Allocator, s: []const u8) ![]const u8 {
    if (std.unicode.utf8ValidateSlice(s)) return s;
    const out = try arena.dupe(u8, s);
    for (out) |*b| {
        if (b.* >= 0x80) b.* = '?';
    }
    return out;
}

fn valOptSafeStr(arena: Allocator, s: []const u8) !bcif.Value {
    if (s.len == 0) return valUnknown();
    return valPresent(try sanitizeUtf8(arena, s));
}

fn fmtInt(arena: Allocator, v: anytype) ![]const u8 {
    return std.fmt.allocPrint(arena, "{d}", .{v});
}

fn fmtFixed(arena: Allocator, comptime fmt: []const u8, v: f64) ![]const u8 {
    return std.fmt.allocPrint(arena, fmt, .{v});
}

fn makeSingleRowCategory(
    arena: Allocator,
    name: []const u8,
    names: []const []const u8,
    vals: []const bcif.Value,
) !bcif.Category {
    std.debug.assert(names.len == vals.len);
    const cols = try arena.alloc(bcif.Column, names.len);
    for (names, vals, 0..) |cn, v, i| {
        const arr = try arena.alloc(bcif.Value, 1);
        arr[0] = v;
        cols[i] = .{ .name = cn, .values = arr };
    }
    return .{ .name = name, .columns = cols };
}

fn allocCols(arena: Allocator, col_names: []const []const u8, n_rows: usize) !struct {
    cols: []bcif.Column,
    bufs: [][]bcif.Value,
} {
    const cols = try arena.alloc(bcif.Column, col_names.len);
    const bufs = try arena.alloc([]bcif.Value, col_names.len);
    for (col_names, 0..) |cn, i| {
        const buf = try arena.alloc(bcif.Value, n_rows);
        bufs[i] = buf;
        cols[i] = .{ .name = cn, .values = buf };
    }
    return .{ .cols = cols, .bufs = bufs };
}

fn entityIdForSubunit(asm_out: *const prep.PreparedAssembly, sub: prep.types.Subunit) []const u8 {
    if (sub.entity_idx) |eidx| {
        if (eidx < asm_out.entities.len) return asm_out.entities[eidx].id;
    }
    return "";
}

fn buildCommonMetadataCategories(
    arena: Allocator,
    cats: *std.ArrayListUnmanaged(bcif.Category),
    first: *const prep.PreparedAssembly,
    ens_meta: ?*const prep.PreparedEnsemble,
    opts: EncodeOptions,
) !void {
    // 1. _entry
    try cats.append(arena, try makeSingleRowCategory(
        arena,
        "entry",
        &.{"id"},
        &.{valPresent(first.entry_id)},
    ));

    // 2. _exptl (if experimental method present)
    if (first.exp_method.len > 0) {
        try cats.append(arena, try makeSingleRowCategory(
            arena,
            "exptl",
            &.{"method"},
            &.{valPresent(first.exp_method)},
        ));
    }

    // 3. _zbiokit_prep
    const conf_count: usize = if (ens_meta) |e| e.conformers.len else 1;
    const total_comb: u64 = if (ens_meta) |e| e.total_combinations else 1;
    const truncated = if (ens_meta) |e| e.truncated else false;
    const altloc_sites: usize = if (ens_meta) |e| e.altloc_site_count else 0;
    const microhet_sites: usize = if (ens_meta) |e| e.microheterogeneity_sites else 0;
    const hetero_groups: usize = if (ens_meta) |e| e.hetero_overlap_groups else 0;
    const pruned_clashes: usize = if (ens_meta) |e| e.pruned_clashes else 0;

    try cats.append(arena, try makeSingleRowCategory(
        arena,
        "zbiokit_prep",
        &.{
            "assembly_id",
            "assembly_details",
            "resolution",
            "conformer_count",
            "total_combinations",
            "truncated",
            "altloc_site_count",
            "microheterogeneity_sites",
            "hetero_overlap_groups",
            "pruned_clashes",
            "is_ca_only",
            "unk_residues",
            "removed_symmetry_clashes",
            "removed_symmetry_waters",
            "removed_hd_duplicates",
            "fallback_asym",
            "conformer_fallback",
        },
        &.{
            valPresent(first.assembly_id),
            try valOptSafeStr(arena, first.assembly_details),
            if (first.resolution) |r| valPresent(try fmtFixed(arena, "{d:.3}", r)) else valUnknown(),
            valPresent(try fmtInt(arena, conf_count)),
            valPresent(try fmtInt(arena, total_comb)),
            valPresent(if (truncated) "yes" else "no"),
            valPresent(try fmtInt(arena, altloc_sites)),
            valPresent(try fmtInt(arena, microhet_sites)),
            valPresent(try fmtInt(arena, hetero_groups)),
            valPresent(try fmtInt(arena, pruned_clashes)),
            valPresent(if (first.is_ca_only) "yes" else "no"),
            valPresent(try fmtInt(arena, first.unk_residue_count)),
            valPresent(try fmtInt(arena, first.removed_symmetry_clashes)),
            valPresent(try fmtInt(arena, first.removed_symmetry_waters)),
            valPresent(try fmtInt(arena, first.removed_hd_duplicates)),
            valPresent(if (opts.fallback_asym) "yes" else "no"),
            valPresent(opts.conformer_fallback),
        },
    ));

    // 4. _entity
    if (first.entities.len > 0) {
        const c = try allocCols(arena, &.{ "id", "type", "pdbx_description" }, first.entities.len);
        for (first.entities, 0..) |ent, i| {
            c.bufs[0][i] = valPresent(ent.id);
            c.bufs[1][i] = valPresent(ent.entity_type.name());
            c.bufs[2][i] = try valOptSafeStr(arena, ent.description);
        }
        try cats.append(arena, .{ .name = "entity", .columns = c.cols });

        // 5. _entity_poly
        var n_poly: usize = 0;
        var n_seq: usize = 0;
        for (first.entities) |ent| {
            if (ent.entity_type == .polymer) {
                n_poly += 1;
                n_seq += ent.sequence.len;
            }
        }
        if (n_poly > 0) {
            const pc = try allocCols(arena, &.{ "entity_id", "type" }, n_poly);
            var pi: usize = 0;
            for (first.entities) |ent| {
                if (ent.entity_type != .polymer) continue;
                pc.bufs[0][pi] = valPresent(ent.id);
                pc.bufs[1][pi] = valPresent(ent.polymer_type.name());
                pi += 1;
            }
            try cats.append(arena, .{ .name = "entity_poly", .columns = pc.cols });
        }

        // 6. _entity_poly_seq (full polymer sequence for self-contained loop/missing repair)
        if (n_seq > 0) {
            const sc = try allocCols(arena, &.{ "entity_id", "num", "mon_id", "hetero" }, n_seq);
            var si: usize = 0;
            for (first.entities) |ent| {
                if (ent.entity_type != .polymer) continue;
                for (ent.sequence) |mon| {
                    sc.bufs[0][si] = valPresent(ent.id);
                    sc.bufs[1][si] = valPresent(try fmtInt(arena, mon.num));
                    sc.bufs[2][si] = valPresent(mon.comp_id);
                    sc.bufs[3][si] = valPresent(if (mon.hetero) "y" else "n");
                    si += 1;
                }
            }
            try cats.append(arena, .{ .name = "entity_poly_seq", .columns = sc.cols });
        }
    }

    // 7. _zbiokit_conformer
    if (ens_meta) |ens| {
        if (ens.conformers.len > 0) {
            const cc = try allocCols(arena, &.{
                "model_num",
                "label",
                "weight",
                "atoms",
                "subunits",
                "covalent_units",
            }, ens.conformers.len);
            for (ens.conformers, 0..) |*conf, i| {
                cc.bufs[0][i] = valPresent(try fmtInt(arena, conf.model_num));
                cc.bufs[1][i] = valPresent(conf.conformer_label);
                cc.bufs[2][i] = valPresent(try fmtFixed(arena, "{d:.6}", conf.conformer_weight));
                cc.bufs[3][i] = valPresent(try fmtInt(arena, conf.atoms.len));
                cc.bufs[4][i] = valPresent(try fmtInt(arena, conf.subunits.len));
                cc.bufs[5][i] = valPresent(try fmtInt(arena, conf.covalent_unit_count));
            }
            try cats.append(arena, .{ .name = "zbiokit_conformer", .columns = cc.cols });
        }
    } else {
        try cats.append(arena, try makeSingleRowCategory(
            arena,
            "zbiokit_conformer",
            &.{ "model_num", "label", "weight", "atoms", "subunits", "covalent_units" },
            &.{
                valPresent(try fmtInt(arena, first.model_num)),
                valPresent(first.conformer_label),
                valPresent(try fmtFixed(arena, "{d:.6}", first.conformer_weight)),
                valPresent(try fmtInt(arena, first.atoms.len)),
                valPresent(try fmtInt(arena, first.subunits.len)),
                valPresent(try fmtInt(arena, first.covalent_unit_count)),
            },
        ));
    }

    // 8. _zbiokit_subunit
    if (first.subunits.len > 0) {
        const sc = try allocCols(arena, &.{
            "id",
            "label",
            "orig_asym_id",
            "orig_auth_asym_id",
            "entity_id",
            "oper_id",
            "oper_name",
            "entity_type",
            "polymer_type",
            "same_type_unit_id",
            "covalent_unit_id",
            "prd_id",
            "is_cyclic",
        }, first.subunits.len);
        for (first.subunits, 0..) |sub, i| {
            sc.bufs[0][i] = valPresent(try fmtInt(arena, sub.id));
            sc.bufs[1][i] = valPresent(sub.label);
            sc.bufs[2][i] = valPresent(sub.asym_id);
            sc.bufs[3][i] = try valOptSafeStr(arena, sub.auth_asym_id);
            sc.bufs[4][i] = try valOptSafeStr(arena, entityIdForSubunit(first, sub));
            sc.bufs[5][i] = valPresent(sub.oper_key);
            sc.bufs[6][i] = try valOptSafeStr(arena, sub.oper_name);
            sc.bufs[7][i] = valPresent(sub.entity_type.name());
            sc.bufs[8][i] = valPresent(sub.polymer_type.name());
            sc.bufs[9][i] = valPresent(try fmtInt(arena, sub.same_type_unit_id));
            sc.bufs[10][i] = valPresent(try fmtInt(arena, sub.covalent_unit_id));
            sc.bufs[11][i] = try valOptSafeStr(arena, sub.prd_id);
            sc.bufs[12][i] = valPresent(if (sub.is_cyclic) "yes" else "no");
        }
        try cats.append(arena, .{ .name = "zbiokit_subunit", .columns = sc.cols });
    }

    // 9. _zbiokit_missing_span
    var n_missing_spans: usize = 0;
    for (first.sequence_maps) |sm| n_missing_spans += sm.missing_spans.len;
    if (n_missing_spans > 0) {
        const mc = try allocCols(arena, &.{
            "subunit_id",
            "subunit_label",
            "entity_id",
            "seq_start",
            "seq_end",
            "length",
            "is_nterm",
            "is_cterm",
        }, n_missing_spans);
        var mi: usize = 0;
        for (first.sequence_maps) |sm| {
            const sub_label = if (sm.subunit_id < first.subunits.len) first.subunits[sm.subunit_id].label else "";
            const ent_id = if (sm.entity_idx < first.entities.len) first.entities[sm.entity_idx].id else "";
            for (sm.missing_spans) |sp| {
                mc.bufs[0][mi] = valPresent(try fmtInt(arena, sm.subunit_id));
                mc.bufs[1][mi] = try valOptSafeStr(arena, sub_label);
                mc.bufs[2][mi] = try valOptSafeStr(arena, ent_id);
                mc.bufs[3][mi] = valPresent(try fmtInt(arena, sp.seq_start));
                mc.bufs[4][mi] = valPresent(try fmtInt(arena, sp.seq_end));
                mc.bufs[5][mi] = valPresent(try fmtInt(arena, sp.length));
                mc.bufs[6][mi] = valPresent(if (sp.is_nterm) "yes" else "no");
                mc.bufs[7][mi] = valPresent(if (sp.is_cterm) "yes" else "no");
                mi += 1;
            }
        }
        try cats.append(arena, .{ .name = "zbiokit_missing_span", .columns = mc.cols });
    }

    // 10. _pdbx_struct_mod_residue
    if (first.mod_residues.len > 0) {
        const mc = try allocCols(arena, &.{
            "label_asym_id",
            "label_seq_id",
            "label_comp_id",
            "parent_comp_id",
            "details",
        }, first.mod_residues.len);
        for (first.mod_residues, 0..) |mr, i| {
            const asym = if (mr.subunit_id < first.subunits.len) first.subunits[mr.subunit_id].label else mr.asym_id;
            mc.bufs[0][i] = valPresent(asym);
            mc.bufs[1][i] = valPresent(try fmtInt(arena, mr.seq_id));
            mc.bufs[2][i] = valPresent(mr.comp_id);
            mc.bufs[3][i] = try valOptSafeStr(arena, mr.parent_comp_id);
            mc.bufs[4][i] = try valOptSafeStr(arena, mr.details);
        }
        try cats.append(arena, .{ .name = "pdbx_struct_mod_residue", .columns = mc.cols });
    }

    // 11. _struct_conn
    if (first.bonds.len > 0) {
        const bc = try allocCols(arena, &.{
            "id",
            "conn_type_id",
            "ptnr1_label_asym_id",
            "ptnr1_label_comp_id",
            "ptnr1_label_seq_id",
            "ptnr1_label_atom_id",
            "ptnr2_label_asym_id",
            "ptnr2_label_comp_id",
            "ptnr2_label_seq_id",
            "ptnr2_label_atom_id",
            "zbiokit_cross_symmetry",
        }, first.bonds.len);
        for (first.bonds, 0..) |b, i| {
            bc.bufs[0][i] = valPresent(try std.fmt.allocPrint(arena, "conn{d}", .{i + 1}));
            bc.bufs[1][i] = valPresent(b.conn_type.name());
            bc.bufs[2][i] = valPresent(first.subunits[b.subunit_a].label);
            bc.bufs[3][i] = valPresent(b.comp_a);
            bc.bufs[4][i] = if (b.seq_a != 0) valPresent(try fmtInt(arena, b.seq_a)) else valNa();
            bc.bufs[5][i] = valPresent(b.atom_name_a);
            bc.bufs[6][i] = valPresent(first.subunits[b.subunit_b].label);
            bc.bufs[7][i] = valPresent(b.comp_b);
            bc.bufs[8][i] = if (b.seq_b != 0) valPresent(try fmtInt(arena, b.seq_b)) else valNa();
            bc.bufs[9][i] = valPresent(b.atom_name_b);
            bc.bufs[10][i] = valPresent(if (b.cross_symmetry) "yes" else "no");
        }
        try cats.append(arena, .{ .name = "struct_conn", .columns = bc.cols });
    }
}

fn appendAtomSiteCategory(
    arena: Allocator,
    cats: *std.ArrayListUnmanaged(bcif.Category),
    conformers: []const prep.PreparedAssembly,
) !void {
    var total_atoms: usize = 0;
    for (conformers) |*conf| total_atoms += conf.atoms.len;
    if (total_atoms == 0) return;

    const ac = try allocCols(arena, &.{
        "group_PDB",
        "id",
        "type_symbol",
        "label_atom_id",
        "label_alt_id",
        "label_comp_id",
        "label_asym_id",
        "label_entity_id",
        "label_seq_id",
        "pdbx_PDB_ins_code",
        "Cartn_x",
        "Cartn_y",
        "Cartn_z",
        "occupancy",
        "B_iso_or_equiv",
        "auth_seq_id",
        "auth_asym_id",
        "pdbx_PDB_model_num",
        "zbiokit_subunit_id",
        "zbiokit_same_type_unit_id",
        "zbiokit_covalent_unit_id",
    }, total_atoms);

    var row: usize = 0;
    var global_serial: u32 = 1;
    for (conformers) |*conf| {
        const model_str = try fmtInt(arena, conf.model_num);
        // Pre-format per-subunit integer IDs once per conformer.
        const sub_id_strs = try arena.alloc([]const u8, conf.subunits.len);
        const st_id_strs = try arena.alloc([]const u8, conf.subunits.len);
        const cv_id_strs = try arena.alloc([]const u8, conf.subunits.len);
        const ent_id_vals = try arena.alloc(bcif.Value, conf.subunits.len);
        for (conf.subunits, 0..) |sub, si| {
            sub_id_strs[si] = try fmtInt(arena, sub.id);
            st_id_strs[si] = try fmtInt(arena, sub.same_type_unit_id);
            cv_id_strs[si] = try fmtInt(arena, sub.covalent_unit_id);
            const eid = entityIdForSubunit(conf, sub);
            ent_id_vals[si] = if (eid.len > 0) valPresent(eid) else valUnknown();
        }

        for (conf.atoms) |a| {
            const sub = conf.subunits[a.subunit_id];
            ac.bufs[0][row] = valPresent(if (a.is_hetatm) "HETATM" else "ATOM");
            ac.bufs[1][row] = valPresent(try fmtInt(arena, global_serial));
            global_serial += 1;
            ac.bufs[2][row] = valPresent(a.type_symbol);
            ac.bufs[3][row] = valPresent(a.atom_name);
            ac.bufs[4][row] = if (a.alt_id != 0 and a.alt_id < 128)
                valPresent(&ascii_chars[a.alt_id])
            else
                valNa();
            ac.bufs[5][row] = valPresent(a.comp_id);
            ac.bufs[6][row] = valPresent(sub.label);
            ac.bufs[7][row] = ent_id_vals[a.subunit_id];
            ac.bufs[8][row] = if (a.seq_id != 0) valPresent(try fmtInt(arena, a.seq_id)) else valNa();
            ac.bufs[9][row] = if (a.ins_code != 0 and a.ins_code < 128)
                valPresent(&ascii_chars[a.ins_code])
            else
                valUnknown();
            ac.bufs[10][row] = valPresent(try fmtFixed(arena, "{d:.3}", a.x));
            ac.bufs[11][row] = valPresent(try fmtFixed(arena, "{d:.3}", a.y));
            ac.bufs[12][row] = valPresent(try fmtFixed(arena, "{d:.3}", a.z));
            ac.bufs[13][row] = valPresent(try fmtFixed(arena, "{d:.2}", a.occupancy));
            ac.bufs[14][row] = valPresent(try fmtFixed(arena, "{d:.2}", a.b_factor));
            ac.bufs[15][row] = valPresent(try fmtInt(arena, a.auth_seq_id));
            ac.bufs[16][row] = valPresent(sub.label);
            ac.bufs[17][row] = valPresent(model_str);
            ac.bufs[18][row] = valPresent(sub_id_strs[a.subunit_id]);
            ac.bufs[19][row] = valPresent(if (a.same_type_unit_id == sub.same_type_unit_id)
                st_id_strs[a.subunit_id]
            else
                try fmtInt(arena, a.same_type_unit_id));
            ac.bufs[20][row] = valPresent(if (a.covalent_unit_id == sub.covalent_unit_id)
                cv_id_strs[a.subunit_id]
            else
                try fmtInt(arena, a.covalent_unit_id));
            row += 1;
        }
    }

    try cats.append(arena, .{ .name = "atom_site", .columns = ac.cols });
}

/// Encode a single `PreparedAssembly` into BinaryCIF 0.3.0 bytes (caller owns returned slice).
pub fn encodeAssembly(
    allocator: Allocator,
    asm_out: *const prep.PreparedAssembly,
    opts: EncodeOptions,
) ![]u8 {
    var arena_state = std.heap.ArenaAllocator.init(allocator);
    defer arena_state.deinit();
    const arena = arena_state.allocator();

    var cats: std.ArrayListUnmanaged(bcif.Category) = .empty;
    try buildCommonMetadataCategories(arena, &cats, asm_out, null, opts);
    try appendAtomSiteCategory(arena, &cats, asm_out[0..1]);

    const blk_name = try std.fmt.allocPrint(arena, "{s}_asm{s}", .{ asm_out.entry_id, asm_out.assembly_id });
    const blocks = try arena.alloc(bcif.DataBlock, 1);
    blocks[0] = .{
        .name = blk_name,
        .categories = cats.items,
    };
    const doc: bcif.Document = .{
        .arena = arena_state,
        .blocks = blocks,
    };
    return bcif.encodeWithOptions(allocator, doc, .{ .encoder = "zprep 0.1.0" });
}

/// Encode a `PreparedEnsemble` (single or multi-model) into BinaryCIF 0.3.0 bytes
/// (caller owns returned slice).
pub fn encodeEnsemble(
    allocator: Allocator,
    ens: *const prep.PreparedEnsemble,
    opts: EncodeOptions,
) ![]u8 {
    if (ens.conformers.len == 0) return error.EmptyEnsemble;

    var arena_state = std.heap.ArenaAllocator.init(allocator);
    defer arena_state.deinit();
    const arena = arena_state.allocator();

    const first = &ens.conformers[0];
    var cats: std.ArrayListUnmanaged(bcif.Category) = .empty;
    try buildCommonMetadataCategories(arena, &cats, first, ens, opts);
    try appendAtomSiteCategory(arena, &cats, ens.conformers);

    const blk_name = try std.fmt.allocPrint(arena, "{s}_asm{s}", .{ first.entry_id, first.assembly_id });
    const blocks = try arena.alloc(bcif.DataBlock, 1);
    blocks[0] = .{
        .name = blk_name,
        .categories = cats.items,
    };
    const doc: bcif.Document = .{
        .arena = arena_state,
        .blocks = blocks,
    };
    return bcif.encodeWithOptions(allocator, doc, .{ .encoder = "zprep 0.1.0" });
}

test "bcif round-trip preserves multi-model conformers, entity_poly_seq, missing spans, and coordinates" {
    const alloc = std.testing.allocator;
    const sample =
        \\data_TEST
        \\_entry.id TEST
        \\_exptl.method 'X-RAY DIFFRACTION'
        \\_refine.ls_d_res_high 1.45
        \\#
        \\loop_
        \\_entity.id
        \\_entity.type
        \\_entity.pdbx_description
        \\1 polymer 'Test kinase'
        \\2 non-polymer 'ATP'
        \\#
        \\loop_
        \\_entity_poly.entity_id
        \\_entity_poly.type
        \\1 'polypeptide(L)'
        \\#
        \\loop_
        \\_entity_poly_seq.entity_id
        \\_entity_poly_seq.num
        \\_entity_poly_seq.mon_id
        \\_entity_poly_seq.hetero
        \\1 1 ALA n
        \\1 2 GLY n
        \\1 3 SER n
        \\#
        \\loop_
        \\_struct_asym.id
        \\_struct_asym.entity_id
        \\A 1
        \\B 2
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
        \\ATOM 1 C CA . ALA A 1 1.125 2.250 3.375 1.00 12.50 10 A 1
        \\ATOM 2 C CA . SER A 3 4.500 5.625 6.750 1.00 14.00 12 A 1
        \\ATOM 3 O OG A SER A 3 5.100 5.625 6.750 0.65 15.00 12 A 1
        \\ATOM 4 O OG B SER A 3 5.400 5.900 6.750 0.35 16.00 12 A 1
        \\HETATM 5 P PA . ATP B . 8.000 9.000 10.000 1.00 18.00 201 A 1
        \\#
        \\
    ;

    var ens = try prep.prepareMmcifEnsemble(alloc, sample, .{
        .assembly = .asymmetric_unit,
        .altloc_expand = .cartesian,
        .prune_clashes = true,
    });
    defer ens.deinit();

    const encoded = try encodeEnsemble(alloc, &ens, .{ .fallback_asym = true });
    defer alloc.free(encoded);
    try std.testing.expect(bcif.looksLike(encoded));

    var doc = try bcif.parse(alloc, encoded);
    defer doc.deinit();
    try std.testing.expectEqual(@as(usize, 1), doc.blocks.len);
    const blk = doc.blocks[0];

    // Check custom & standard categories
    const prep_cat = blk.category("zbiokit_prep").?;
    try std.testing.expectEqualStrings("yes", prep_cat.column("fallback_asym").?.values[0].text);
    try std.testing.expectEqualStrings("2", prep_cat.column("conformer_count").?.values[0].text);

    const seq_cat = blk.category("entity_poly_seq").?;
    try std.testing.expectEqual(@as(usize, 3), seq_cat.rowCount());
    try std.testing.expectEqualStrings("GLY", seq_cat.column("mon_id").?.values[1].text);

    const miss_cat = blk.category("zbiokit_missing_span").?;
    try std.testing.expectEqual(@as(usize, 1), miss_cat.rowCount());
    try std.testing.expectEqualStrings("2", miss_cat.column("seq_start").?.values[0].text);
    try std.testing.expectEqualStrings("2", miss_cat.column("seq_end").?.values[0].text);

    const conf_cat = blk.category("zbiokit_conformer").?;
    try std.testing.expectEqual(@as(usize, 2), conf_cat.rowCount());

    const atom_cat = blk.category("atom_site").?;
    // 2 conformers x 4 atoms = 8 rows
    try std.testing.expectEqual(@as(usize, 8), atom_cat.rowCount());
    try std.testing.expectEqualStrings("1", atom_cat.column("pdbx_PDB_model_num").?.values[0].text);
    try std.testing.expectEqualStrings("2", atom_cat.column("pdbx_PDB_model_num").?.values[4].text);
    try std.testing.expectEqualStrings("1.125", atom_cat.column("Cartn_x").?.values[0].text);
}
