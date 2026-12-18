"""
reagent_bundle.py

Assembles the reagent download for chosen sites and guides, with no Shiny dependency: the
homology-arm, guide, oligo, SapTrap and genotyping TSVs plus the annotated GenBank records.
Shared by the Reagents tab (modules/reagents_server.py) and the batch app (app_batch.py), so
both produce the same files for the same choices.

Naming goes through a `names` dict of callables so the single-protein app keeps its
{run}_{site}{strand}{distance} names while the batch app uses {gene}_{uniprot}_{site}_{tag}
(see single_names / batch_names).

    python scripts/reagent_bundle.py --run_json data/x/x.run.json --sites 45,120 \\
        --insert FLAG --repair_type ssodn --out x_reagents.zip

Matt Rich, 2026
"""

import argparse
import io
import json
import os
import sys
import zipfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from genbank_export import (  # noqa: E402
    PRIMER_TYPES as GENBANK_PRIMER_TYPES,
    build_gdna_record,
    build_knockin_record,
    load_cds_strand,
    load_exons,
    load_region,
)
from plasmid_assembly import OLIGO_MAX, build_saptrap_site  # noqa: E402
from reagent_sequences import (  # noqa: E402
    PHOS_TAG,
    build_custom_pcr_primers,
    build_ssodn,
    check_primer_binding,
    design_pcr_primers,
    load_tags,
    phos_sides,
    strip_phos,
    reconstruct_wt_arms,
    truncate_arms,
    truncate_arms_with_tolerance,
)

TAGS_PATH = Path(__file__).parent.parent / "tables" / "tags.tsv"

# arm-length defaults by repair type (the Reagents tab's defaults)
ARM_DEFAULTS = {"ha": 1000, "ssodn": 35, "amplicon": 35, "plasmid": 57}

# defaults for the repair-specific options the Reagents tab exposes as inputs.
# pcr_mode "basic" designs both binding regions from the template (the original
# behaviour); "advanced" takes the user's own primers, one arm length and one 5'
# phosphate choice per primer. The Reagents tab sets it from its Advanced tab and the
# batch app from a reagent set's per-insert `primers` (supplied_primer_opts); the CLI
# leaves it at "basic", so a run that names no primers designs them as it always did.
OPTION_DEFAULTS = {"pcr_tm": 60.0, "pcr_phos": False, "pcr_fwd_ext": "", "pcr_rev_ext": "",
                   "pcr_mode": "basic", "pcr_arm": None,
                   "pcr_fwd_primer": "", "pcr_rev_primer": "",
                   "pcr_fwd_arm": 35, "pcr_rev_arm": 35,
                   "pcr_max_mismatch": 0,
                   "saptrap_tm": 60.0, "saptrap_tolerance": 0.2, "saptrap_genbank": False}

# which strand of the insert template each supplied primer must anneal to
PCR_PRIMER_STRANDS = {"fwd": "+", "rev": "-"}


def primer_verdicts(insert, opts):
    """{'fwd': verdict, 'rev': verdict} from check_primer_binding for advanced mode."""
    return {
        side: check_primer_binding(
            opts.get("pcr_{}_primer".format(side), ""), insert or "",
            max_mismatch=int(opts.get("pcr_max_mismatch", 0)),
            expect_strand=strand,
        )
        for side, strand in PCR_PRIMER_STRANDS.items()
    }


def amplicon_errors(repair, insert, opts, verdicts=None):
    """Reasons the advanced amplicon primers can't be used ([] when they can).

    Consulted by both the Reagents tab (to replace the download button with the
    reasons) and oligos_tsv (which refuses to emit), so the two cannot disagree.
    Only advanced mode can fail here: basic mode designs its own primers and
    always returns [].
    """
    if repair != "amplicon" or opts.get("pcr_mode") != "advanced":
        return []
    if not insert:
        return ["No insert sequence — the tag DNA is the PCR template."]
    verdicts = verdicts or primer_verdicts(insert, opts)
    errors = []
    for side, label in (("fwd", "Forward"), ("rev", "Reverse")):
        verdict = verdicts[side]
        if not verdict["acceptable"]:
            errors.append("{} primer: {}.".format(label, verdict["reason"]))
    return errors


def supplied_primer_opts(base, primers, arm_len):
    """Bundle options for one insert's supplied PCR primers, or `base` unchanged.

    `primers` is one {"fwd", "rev", "max_mismatch"} entry (batch_state keeps them per
    insert name). With no entry, or either primer blank, the options stay in basic mode
    so that insert is auto-designed exactly as before — only a complete pair switches
    the set to advanced.
    """
    opts = {**OPTION_DEFAULTS, **(base or {})}
    fwd = strip_phos((primers or {}).get("fwd", "")).strip().upper()
    rev = strip_phos((primers or {}).get("rev", "")).strip().upper()
    if not (fwd and rev):
        return opts
    opts.update({"pcr_mode": "advanced", "pcr_fwd_primer": fwd, "pcr_rev_primer": rev,
                 "pcr_fwd_arm": int(arm_len), "pcr_rev_arm": int(arm_len),
                 "pcr_max_mismatch": int((primers or {}).get("max_mismatch", 0) or 0)})
    return opts


def primer_report(insert, opts):
    """[(level, text)] describing both supplied primers against the template.

    level is one of ok / error / warn / hint, so a caller renders it with its own
    classes. Shared by the Reagents tab's live report and the batch Setup card, so the
    two can never describe the same primers differently.
    """
    lines = []
    if not (opts.get("pcr_fwd_primer") or opts.get("pcr_rev_primer")):
        return [("hint", "Enter both primers to check them against the template.")]
    verdicts = primer_verdicts(insert, opts) if insert else None
    for side, label in (("fwd", "Forward"), ("rev", "Reverse")):
        primer = strip_phos(opts.get("pcr_{}_primer".format(side), ""))
        if not primer:
            lines.append(("error", "✖ {} primer: no sequence entered.".format(label)))
            continue
        if verdicts is None:
            continue
        verdict = verdicts[side]
        if not verdict["found"]:
            lines.append(("error", "✖ {}: {}.".format(label, verdict["reason"])))
            continue
        where = "binds template {}–{} ({} strand), {} mismatch{}, Tm {:.1f} °C".format(
            verdict["start"] + 1, verdict["end"], verdict["strand"],
            verdict["mismatches"], "" if verdict["mismatches"] == 1 else "es", verdict["tm"])
        lines.append(("ok" if verdict["acceptable"] else "error",
                      "{} {}: {}.".format("✔" if verdict["acceptable"] else "✖", label, where)))
        if not verdict["acceptable"]:
            lines.append(("error", "   {}.".format(verdict["reason"])))
        if verdict["unmatched_5p"]:
            lines.append(("hint", "   {} nt 5′ tail not in the template (overhang).".format(
                verdict["unmatched_5p"])))
        if verdict["omitted_bases"]:
            lines.append(("warn", "⚠ {} primer binds {} nt inside the template — the amplicon "
                                  "omits those tag bases.".format(label, verdict["omitted_bases"])))
    if not insert:
        lines.append(("warn", "⚠ No template to check against — set the insert sequence."))
    return lines


def prepend_ext(seq, ext):
    """Add a 5' extension, keeping a /5Phos/ modifier at the very 5' end.

    /5Phos/ is an IDT modifier, not a base, so an extension prepended ahead of
    it would order the ordered oligo wrongly.
    """
    if not ext:
        return seq
    if seq.startswith(PHOS_TAG):
        return PHOS_TAG + ext + seq[len(PHOS_TAG):]
    return ext + seq


def oligo_length(seq):
    """Length of an oligo in bases, ignoring a /5Phos/ modifier."""
    return len(seq[len(PHOS_TAG):] if seq.startswith(PHOS_TAG) else seq)


def primer_note(seq, arm_len, primer_len, verdict):
    """notes-column text for one supplied primer: where it binds and how long it is.

    total is arm + binding sequence; an optional 5' extension is reported
    separately rather than folded into it.
    """
    total = arm_len + primer_len
    parts = ["match={}-{}({})".format(verdict["start"] + 1, verdict["end"], verdict["strand"]),
             "mm={}".format(verdict["mismatches"]),
             "tm={:.1f}".format(verdict["tm"]),
             "arm={}".format(arm_len),
             "total={}".format(total)]
    ext = oligo_length(seq) - total
    if ext:
        parts.append("ext={}".format(ext))
    if verdict["unmatched_5p"]:
        parts.append("tail={}".format(verdict["unmatched_5p"]))
    if verdict["omitted_bases"]:
        parts.append("omits={}nt".format(verdict["omitted_bases"]))
    return " ".join(parts)


def load_tag_table(path=TAGS_PATH):
    """Insert library {name: dna} from tables/tags.tsv ({} when absent)."""
    return load_tags(path) if Path(path).exists() else {}


def add_guide_ids(df):
    """Add the guide_id column ({strand}_{pam_fwd_start}_{spacer}) to a reagents frame."""
    df["guide_id"] = (df["guide_strand"].astype(str) + "_" + df["pam_fwd_start"].astype(str)
                      + "_" + df["spacer"].astype(str))
    return df


def load_reagents_tsv(path):
    """Read a {run}.reagents.tsv with guide_id added."""
    return add_guide_ids(pd.read_csv(path, sep="\t"))


def default_guides(df, sites):
    """{residue_index: guide_id} picking the guide nearest the insertion for each site."""
    out = {}
    if df is None:
        return out
    sub = df[df["residue_index"].isin([int(s) for s in sites])]
    # rows sort by distance, so the first per residue is the nearest guide
    for rid, grp in sub.sort_values("distance", kind="stable").groupby("residue_index"):
        out[int(rid)] = str(grp.iloc[0]["guide_id"])
    return out


def wt_arms_for_row(row):
    """Return (wt_left, wt_right, wt_is_true) for a reagents row.

    Prefers the genuine left_arm_wt/right_arm_wt TSV columns; falls back to
    reconstructing WT arms from the recorded mutation for older TSVs. These
    feed truncate_arms/truncate_arms_with_tolerance so a recut-blocking
    mutation farther than arm_length from the junction still gets included
    rather than truncated away. wt_is_true is False when reconstruction
    failed and only the mutated arms are available.
    """
    if "left_arm_wt" in row and "right_arm_wt" in row:
        return str(row["left_arm_wt"]), str(row["right_arm_wt"]), True
    recon = reconstruct_wt_arms(
        str(row["left_arm"]), str(row["right_arm"]),
        int(row["insert_pos"]),
        str(row.get("recut_block_method", "") or ""),
        str(row.get("mutation_desc", "") or ""),
    )
    if recon is not None:
        return recon[0], recon[1], True
    return str(row["left_arm"]), str(row["right_arm"]), False


def select_rows(df, selection, arm_len, repair, tolerance=0.2):
    """List of (row, left_arm, right_arm) for each selected guide.

    selection is {residue_index: iterable of guide_id}. For the SapTrap long-arm
    (PCR-primer) path, arms are widened on the far/outer side per tolerance so
    sapi_amplification_primers has room to search; every other repair type gets the
    plain exact truncation.
    """
    out = []
    if df is None or not selection:
        return out
    use_widened = repair == "plasmid" and arm_len > OLIGO_MAX
    for rid, gid_set in selection.items():
        for gid in gid_set:
            matches = df[(df["residue_index"] == rid) & (df["guide_id"] == gid)]
            if matches.empty:
                continue
            row = matches.iloc[0]
            wt_left_src, wt_right_src, wt_is_true = wt_arms_for_row(row)
            wt_kwargs = dict(
                left_arm_wt=wt_left_src if wt_is_true else None,
                right_arm_wt=wt_right_src if wt_is_true else None,
            )
            try:
                if use_widened:
                    left, right = truncate_arms_with_tolerance(
                        str(row["left_arm"]), str(row["right_arm"]), arm_len, tolerance,
                        **wt_kwargs,
                    )
                else:
                    left, right = truncate_arms(
                        str(row["left_arm"]), str(row["right_arm"]), arm_len, **wt_kwargs,
                    )
            except ValueError:
                continue
            out.append((row, left, right))
    return out


def guide_label(row):
    """Compact guide label: {site}{strand}{distance} e.g. K45+3."""
    return "{}{}{}{}".format(
        row["amino_acid"], int(row["residue_index"]),
        str(row["guide_strand"]), int(row["distance"]),
    )


def site_name(row):
    """Site label {aa}{residue}, e.g. K45."""
    return "{}{}".format(row["amino_acid"], int(row["residue_index"]))


def tag_label(name):
    """Tag name for use in reagent names; 'custom' for a custom insert."""
    return "custom" if not name or name == "Custom" else name.replace(" ", "-")


def single_names(rn, tag):
    """Naming of the single-protein Reagents tab: {rn}_{site} arms, {rn}_{K45+3} guides."""
    return {
        "zip": rn,
        "record": rn,
        "arm": lambda row: "{}_{}".format(rn, site_name(row)),
        "guide": lambda row: "{}_{}".format(rn, guide_label(row)),
        "oligo": lambda row: "{}_{}_{}".format(rn, guide_label(row), tag),
        "saptrap": lambda row, name: name,
        "saptrap_gb": lambda row, rec: "{}_{}_saptrap.gb".format(rn, rec.id),
        "genbank": lambda row: "{}_{}".format(rn, guide_label(row)),
    }


def batch_names(prefix, tag, ranks=None):
    """Batch naming: every reagent of a site is {prefix}_{site}_{tag}, e.g. trxr-1_Q17745_K45_FLAG.

    With `ranks` ({residue_index: label}) the label joins the name as
    trxr-1_Q17745_K45_r1_FLAG, or trxr-1_Q17745_M1_Nterm_FLAG at an end. The batch's output
    is reagents rather than the site itself, so the label says where this one came from — r1
    is the app's first choice among the equally-scoring internal regions, and a terminus is
    named for its end rather than ranked, since it was never compared against them. Labels
    are reproducible for the same scores (see utils.scoring.pick_suggested_regions); a
    hand-added site has none and is left bare. A batch saved before labels existed holds a
    bare rank number, which still reads as r{n}.

    One guide per site in the batch app, so strand and distance stay out of the name (they
    remain columns of the guides TSV). SapTrap oligos, bare {site}_sgRNA_top from
    plasmid_assembly, get the same base so a combined file has no collisions.
    """
    def base(row):
        label = (ranks or {}).get(int(row["residue_index"]))
        label = "r{}".format(label) if str(label).isdigit() else label
        site = site_name(row) if label is None else "{}_{}".format(site_name(row), label)
        return "{}_{}_{}".format(prefix, site, tag)

    return {
        "zip": "{}_{}".format(prefix, tag),
        "record": prefix,
        "arm": base,
        "guide": base,
        "oligo": base,
        "saptrap": lambda row, name: base(row) + name[len(site_name(row)):],
        "saptrap_gb": lambda row, rec: "{}_saptrap.gb".format(base(row)),
        "genbank": base,
    }


def ha_tsv(rows, names):
    """[name]_homology-arms.tsv: name, 5p_HA, 3p_HA, guide."""
    lines = ["name\t5p_HA\t3p_HA\tguide"]
    for row, left, right in rows:
        lines.append("{}\t{}\t{}\t{}".format(names["arm"](row), left, right, str(row["spacer"])))
    return "\n".join(lines) + "\n"


def guides_tsv(rows, names):
    """[name]_guides.tsv: name, guide sequence."""
    lines = ["name\tsequence"]
    for row, left, right in rows:
        lines.append("{}\t{}".format(names["guide"](row), str(row["spacer"])))
    return "\n".join(lines) + "\n"


def oligos_tsv(rows, names, repair, insert, opts):
    """[name]_oligos.tsv for ssodn/amplicon; None when not applicable."""
    if repair not in ("ssodn", "amplicon"):
        return None
    lines = ["name\tsequence\tnotes"]
    for row, left, right in rows:
        base = names["oligo"](row)
        cut = int(row["cut_pos"])
        ins = int(row["insert_pos"])
        if repair == "ssodn":
            seq, _, _ = build_ssodn(left, right, insert, cut, ins, True)
            lines.append("{}_repair\t{}\t".format(base, seq))
        elif repair == "amplicon" and insert and opts.get("pcr_mode") == "advanced":
            errors = amplicon_errors(repair, insert, opts)
            if errors:
                raise ValueError("Supplied PCR primers can't be used: " + " ".join(errors))
            # sized from the stored arms rather than the arms select_rows
            # truncated, so a per-primer arm may exceed the tab's arm length
            # without changing the arms written to the homology-arm TSV
            wt_left, wt_right, wt_is_true = wt_arms_for_row(row)
            # the phosphate follows this row's cut/insert geometry, exactly as in
            # basic mode — the primer sequences are shared, the modifier is not
            phos_fwd, phos_rev = phos_sides(cut, ins)
            (_, fwd), (_, rev), meta = build_custom_pcr_primers(
                str(row["left_arm"]), str(row["right_arm"]),
                opts["pcr_fwd_primer"], opts["pcr_rev_primer"],
                opts["pcr_fwd_arm"], opts["pcr_rev_arm"],
                opts["pcr_phos"] and phos_fwd, opts["pcr_phos"] and phos_rev,
                left_arm_wt=wt_left if wt_is_true else None,
                right_arm_wt=wt_right if wt_is_true else None,
            )
            fwd = prepend_ext(fwd, opts["pcr_fwd_ext"])
            rev = prepend_ext(rev, opts["pcr_rev_ext"])
            verdicts = primer_verdicts(insert, opts)
            for side, suffix, seq in (("fwd", "F", fwd), ("rev", "R", rev)):
                lines.append("{}_amp_{}\t{}\t{}".format(
                    base, suffix, seq,
                    primer_note(seq, meta["{}_arm".format(side)],
                                len(meta["{}_bind".format(side)]), verdicts[side])))

        elif repair == "amplicon" and insert:
            # the Reagents tab's Basic tab carries its own arm length; when it is
            # unset (CLI, batch) the arms arrive already truncated by select_rows
            amp_left, amp_right = left, right
            if opts.get("pcr_arm"):
                wt_left, wt_right, wt_is_true = wt_arms_for_row(row)
                amp_left, amp_right = truncate_arms(
                    str(row["left_arm"]), str(row["right_arm"]), int(opts["pcr_arm"]),
                    left_arm_wt=wt_left if wt_is_true else None,
                    right_arm_wt=wt_right if wt_is_true else None,
                )
            (_, fwd), (_, rev), meta = design_pcr_primers(
                amp_left, amp_right, insert, opts["pcr_tm"], opts["pcr_phos"], cut, ins
            )
            fwd = prepend_ext(fwd, opts["pcr_fwd_ext"])
            rev = prepend_ext(rev, opts["pcr_rev_ext"])
            notes = "fallback=True" if meta["used_fallback"] else ""
            lines.append("{}_amp_F\t{}\t{}".format(base, fwd, notes))
            lines.append("{}_amp_R\t{}\t{}".format(base, rev, notes))
    return "\n".join(lines) + "\n" if len(lines) > 1 else None


def saptrap_tsv(rows, names, arm_len, opts):
    """[name]_saptrap-oligos.tsv plus (filename, SeqRecord) pairs when GenBank is on."""
    lines = ["name\tsequence\tkind\tnotes"]
    gb_pairs = []
    for row, left, right in rows:
        oligo_rows, records = build_saptrap_site(
            row, left, right, tm_target=opts["saptrap_tm"], genbank=opts["saptrap_genbank"],
            arm_length=arm_len, tolerance=opts["saptrap_tolerance"],
        )
        for orow in oligo_rows:
            lines.append("{}\t{}\t{}\t{}".format(
                names["saptrap"](row, orow["name"]), orow["sequence"],
                orow.get("kind", ""), orow.get("notes", "")))
        for rec in records:
            gb_pairs.append((names["saptrap_gb"](row, rec), rec))
    tsv_text = "\n".join(lines) + "\n" if len(lines) > 1 else None
    return tsv_text, gb_pairs


# genotyping pair -> short label used in primer names and displays, in display order
GENO_LABELS = {"external": "gt-ext", "5p_junction": "gt-5j", "3p_junction": "gt-3j"}
GENO_TITLES = {"external": "External (spans insert)", "5p_junction": "5′ junction",
               "3p_junction": "3′ junction"}


def genotyping_primer_lines(primers, stem):
    """One dict per primer ({stem}_{pair}_{F|R}) with a note where a sequence is reused."""
    lines = []
    for atype, label in GENO_LABELS.items():
        p = (primers or {}).get(atype)
        if not p:
            continue
        for side, key in (("F", "fwd"), ("R", "rev")):
            lines.append({
                "name": "{}_{}_{}".format(stem, label, side), "pair": atype, "side": side,
                "sequence": p[key + "_seq"], "tm": float(p[key + "_tm"]),
                "product_size": int(p["product_size"]), "note": "",
            })
    # group identical sequences so each reused primer names the others that share it
    by_seq = {}
    for line in lines:
        by_seq.setdefault(line["sequence"], []).append(line["name"])
    for line in lines:
        others = [n for n in by_seq[line["sequence"]] if n != line["name"]]
        # a note only where the same oligo would be ordered twice
        if others:
            line["note"] = "duplicate: same sequence as " + ", ".join(others)
    return lines


def genotyping_tsv(results, df, names, rows):
    """[name]_genotyping-primers.tsv, one primer per line, from {residue: {pair: primer}}."""
    if not results:
        return None
    lines = ["name\tsequence\tpair\ttm\tproduct_size\tguides\tnotes"]
    for rid in sorted(results):
        if not results[rid]:
            continue
        aa = ""
        if df is not None:
            match = df[df["residue_index"] == rid]
            if not match.empty:
                aa = str(match.iloc[0]["amino_acid"])
        site = {"amino_acid": aa, "residue_index": rid}
        # guides of this site, so each primer line points at the guide(s) it goes with
        guides = ",".join(names["guide"](r) for r, _, _ in rows if int(r["residue_index"]) == rid)
        for ln in genotyping_primer_lines(results[rid], names["arm"](site)):
            lines.append("{}\t{}\t{}\t{:.2f}\t{}\t{}\t{}".format(
                ln["name"], ln["sequence"], ln["pair"], ln["tm"],
                ln["product_size"], guides, ln["note"]))
    return "\n".join(lines) + "\n" if len(lines) > 1 else None


def load_genotyping(path, sites):
    """Precomputed {residue: {amplicon_type: primer dict}} from a .reagents.genotyping.tsv."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    gt = pd.read_csv(path, sep="\t")
    gt = gt[gt["residue_index"].isin([int(s) for s in sites])]
    # one primer pair per (residue, amplicon type)
    for r in gt.itertuples():
        out.setdefault(int(r.residue_index), {})[str(r.amplicon_type)] = {
            "fwd_seq": r.fwd_seq, "fwd_tm": float(r.fwd_tm), "rev_seq": r.rev_seq,
            "rev_tm": float(r.rev_tm), "product_size": int(r.product_size)}
    return out


def genbank_records(rows, names, region_fa, genewise, insert, tag, primers_by_site):
    """Two GenBank records per selected guide (WT region and knock-in) as (filename, record).

    The knock-in record is per-guide rather than per-site because the recut-blocking
    edits it annotates are guide-specific. Returns [] when the region FASTA is unavailable.
    """
    region = load_region(region_fa)
    if region is None:
        return []
    exons = load_exons(genewise)
    strand = load_cds_strand(genewise)
    rn = names["record"]
    pairs = []
    for row, left, right in rows:
        label = names["genbank"](row)
        primers = (primers_by_site or {}).get(int(row["residue_index"])) or {}
        wt_left, wt_right, wt_is_true = wt_arms_for_row(row)
        try:
            gdna = build_gdna_record(
                row, region, wt_left, wt_right, exons, primers,
                GENBANK_PRIMER_TYPES, run_name=rn, cds_strand=strand,
            )
            knockin = build_knockin_record(
                row, region, left, right, insert,
                left_wt=wt_left if wt_is_true else None,
                right_wt=wt_right if wt_is_true else None,
                exons=exons, primers=primers, types=GENBANK_PRIMER_TYPES,
                insert_name=tag, run_name=rn, cds_strand=strand,
            )
        except Exception:
            continue
        pairs.append(("{}_gDNA.gb".format(label), gdna))
        pairs.append(("{}_knockin.gb".format(label), knockin))
    return pairs


def _gb_text(rec):
    """A SeqRecord as GenBank text."""
    from Bio import SeqIO
    buf = io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    return buf.getvalue()


def build_files(rows, names, repair, insert, tag, arm_len, opts=None, genotyping=None,
                df=None, region_fa="", genewise=""):
    """Ordered [(filename, text)] of the reagent download, as the Reagents tab ZIP holds it."""
    opts = {**OPTION_DEFAULTS, **(opts or {})}
    zn = names["zip"]
    files = [("{}_homology-arms.tsv".format(zn), ha_tsv(rows, names)),
             ("{}_guides.tsv".format(zn), guides_tsv(rows, names))]
    geno = genotyping_tsv(genotyping, df, names, rows)
    if geno:
        files.append(("{}_genotyping-primers.tsv".format(zn), geno))
    # plasmid mode gets SapTrap oligos; ssODN/amplicon get repair oligos
    if repair == "plasmid":
        tsv_text, gb_pairs = saptrap_tsv(rows, names, arm_len, opts)
        if tsv_text:
            files.append(("{}_saptrap-oligos.tsv".format(zn), tsv_text))
        files += [(fname, _gb_text(rec)) for fname, rec in gb_pairs]
    else:
        oligos = oligos_tsv(rows, names, repair, insert, opts)
        if oligos:
            files.append(("{}_oligos.tsv".format(zn), oligos))
    # annotated GenBank records always ride along with the TSVs
    files += [(fname, _gb_text(rec)) for fname, rec in
              genbank_records(rows, names, region_fa, genewise, insert, tag, genotyping)]
    return files


def write_zip(files, dest=None):
    """Write [(name, text)] to a ZIP at dest (path or buffer); return bytes when dest is None."""
    buf = dest if dest is not None else io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        for name, text in files:
            zf.writestr(name, text)
    if dest is None:
        buf.seek(0)
        return buf.read()
    return None


def run_paths(run_json):
    """(run_name, reagents TSV, region FASTA, Genewise output, genotyping TSV) of a run JSON."""
    from task_registry import companion_path
    with open(run_json) as fh:
        j = json.load(fh)
    gb = j.get("global", {})
    rn, wd = gb.get("run_name", ""), gb.get("working_dir", "")
    args = j.get("tasks", {}).get("REAGENTS_reagents", {}).get("args", {})
    tsv = args.get("output", "")
    # the runner's own *_genewise.* files win over the run JSON's inputs (as in the app)
    prefix = os.path.join(wd, rn + "_genewise") if wd and rn else ""
    fa = [prefix + ".genewise_genomic.fa"] if prefix else []
    gw = [prefix + ".genewise.out.txt"] if prefix else []
    fa.append(args.get("genomic_fasta", ""))
    gw.append(args.get("genewise", ""))
    region_fa = next((p for p in fa if p and os.path.exists(p)), "")
    genewise = next((p for p in gw if p and os.path.exists(p)), "")
    geno = companion_path(tsv, "reagents", "genotyping") if tsv else ""
    return rn, tsv, region_fa, genewise, geno


def main(run_json, sites, insert="", repair_type="ha", arm_length=None, out=None,
         prefix=None, opts=None):
    """Build the reagent ZIP for chosen sites of a finished run; nearest guide per site."""
    tags = load_tag_table()
    rn, tsv, region_fa, genewise, geno_path = run_paths(run_json)
    df = load_reagents_tsv(tsv)
    insert_name = insert if insert in tags else ("Custom" if insert else "")
    insert_seq = tags[insert].upper() if insert in tags else insert.upper()
    tag = tag_label(insert_name)
    arm_len = arm_length or ARM_DEFAULTS.get(repair_type, 500)
    selection = {r: {g} for r, g in default_guides(df, sites).items()}
    rows = select_rows(df, selection, arm_len, repair_type,
                       (opts or {}).get("saptrap_tolerance", 0.2))
    names = batch_names(prefix, tag) if prefix else single_names(rn or "run", tag)
    files = build_files(rows, names, repair_type, insert_seq, tag, arm_len, opts,
                        genotyping=load_genotyping(geno_path, sites), df=df,
                        region_fa=region_fa, genewise=genewise)
    out = out or "{}_reagents.zip".format(names["zip"])
    write_zip(files, out)
    print("wrote {} ({} files, {} guides)".format(out, len(files), len(rows)))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    ap.add_argument("--run_json", required=True)
    ap.add_argument("--sites", required=True, help="comma-separated residue numbers")
    ap.add_argument("--insert", default="", help="tags.tsv name, or a raw DNA sequence")
    ap.add_argument("--repair_type", default="ha", choices=sorted(ARM_DEFAULTS))
    ap.add_argument("--arm_length", type=int, default=None)
    ap.add_argument("--prefix", default=None, help="batch naming prefix, e.g. trxr-1_Q17745")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    main(a.run_json, [int(s) for s in a.sites.split(",") if s.strip()], a.insert,
         a.repair_type, a.arm_length, a.out, a.prefix)
