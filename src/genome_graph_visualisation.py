import argparse
import math
import re
import sys
from collections import defaultdict, deque
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.patches import PathPatch, Patch, Rectangle
from matplotlib.path import Path as MplPath

CLASS_ORDER = ["reference", "insertion", "deletion", "inversion", "other", "missing"]
CLASS_COLOURS = {"reference": "#d9d9d9", "insertion": "#0072B2", "deletion": "#D55E00",
                 "inversion": "#009E73", "other": "#CC79A7", "missing": "#ffffff"}
SAMPLE_COLOURS = ["#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#0072B2", "#D55E00",
                  "#999999", "#F0E442"]
REF_COLOUR = "#bdbdbd"
MIN_WIDTH, PAD = 28.0, 18.0


def bp(n):
    n = abs(int(n))
    if n >= 1_000_000:
        return f"{n / 1e6:.1f} Mb"
    if n >= 1000:
        return f"{n / 1e3:.1f} kb"
    return f"{n} bp"


# ----------------------------------------------------------------- input ---

def read_gfa(path):
    """Return (segments, links) from a minigraph rGFA."""
    segments, links = {}, []
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if f[0] == "S":
                tags = {x[:2]: x[5:] for x in f[3:]}
                if {"SN", "SO", "SR"} - tags.keys():
                    sys.exit("Graph lacks rGFA tags (SN, SO, SR). Was it built by minigraph?")
                if "LN" in tags:
                    length = int(tags["LN"])
                elif f[2] != "*":
                    length = len(f[2])
                else:
                    sys.exit(f"Segment {f[1]} has no sequence and no LN tag.")
                segments[f[1]] = {"length": length, "chrom": tags["SN"],
                                  "offset": int(tags["SO"]), "rank": int(tags["SR"])}
            elif f[0] == "L":
                tags = {x[:2]: x[5:] for x in f[6:]}
                links.append((f[1], f[2], f[3], f[4], int(tags.get("SR", 0))))
    if not segments:
        sys.exit(f"No segments found in {path}")
    return segments, links


def read_alleles(path):
    table = pd.read_csv(path, sep="\t")
    missing = {"chrom", "start", "end", "sample", "class", "path", "length_diff"} - set(table.columns)
    if missing:
        sys.exit(f"{path} lacks columns: {sorted(missing)}")
    table["path"] = table["path"].fillna("*").astype(str)
    return table.rename(columns={"class": "allele_class"})  # "class" is a Python keyword


def parse_region(text, segments):
    if text is None:
        chroms = sorted({s["chrom"] for s in segments.values() if s["rank"] == 0})
        return chroms[0], 0, float("inf")
    match = re.fullmatch(r"(.+):(\d+)-(\d+)", text.replace(",", ""))
    if not match:
        sys.exit("--region must look like chrom:start-end")
    return match.group(1), int(match.group(2)), int(match.group(3))


# ---------------------------------------------------------------- layout ---

def display_width(length):
    return max(math.sqrt(length), MIN_WIDTH)


def build_layout(segments, links, region, max_segments):
    """Place reference segments, alternative segments, arcs and inversions."""
    chrom, r_start, r_end = region
    ref = sorted((s["offset"], name) for name, s in segments.items()
                 if s["rank"] == 0 and s["chrom"] == chrom
                 and s["offset"] < r_end and s["offset"] + s["length"] > r_start)
    ref_ids = [name for _, name in ref]
    if not ref_ids:
        sys.exit(f"No reference segments in {chrom}:{r_start}-{r_end}")
    if len(ref_ids) > max_segments:
        sys.exit(f"{len(ref_ids)} reference segments in view (limit {max_segments}). "
                 "Choose a smaller --region or raise --max-segments.")
    index = {name: i for i, name in enumerate(ref_ids)}

    neighbours = defaultdict(set)
    for a, _, b, _, _ in links:
        neighbours[a].add(b)
        neighbours[b].add(a)

    # Connected groups of non-reference segments and the reference segments they touch.
    seen, components = set(), []
    for name in segments:
        if segments[name]["rank"] == 0 or name in seen:
            continue
        depth, queue, anchors = {name: 0}, deque([name]), set()
        while queue:
            node = queue.popleft()
            for other in neighbours[node]:
                if segments[other]["rank"] > 0 and other not in depth:
                    depth[other] = depth[node] + 1
                    queue.append(other)
                elif segments[other]["rank"] == 0 and other in index:
                    anchors.add(other)
        seen.update(depth)
        if len(anchors) >= 2:
            ordered = sorted(anchors, key=index.get)
            components.append((index[ordered[0]], index[ordered[-1]], depth))
    components.sort(key=lambda c: (c[0], c[1]))

    # x positions: reference segments with a gap column wherever an insertion sits.
    gaps = defaultdict(list)
    bypass = []
    for left, right, depth in components:
        (gaps[left] if right == left + 1 else bypass).append((left, right, depth))
    box = {}
    cursor = 0.0
    for i, name in enumerate(ref_ids):
        width = display_width(segments[name]["length"])
        box[name] = {"x0": cursor, "x1": cursor + width, "y": 0.0}
        cursor += width
        if i in gaps:
            gap_width = 0.0
            row = 0
            x_base = cursor + PAD
            for _, _, depth in gaps[i]:
                levels = defaultdict(list)
                for seg, d in depth.items():
                    levels[d].append(seg)
                x = x_base
                for d in sorted(levels):
                    members = sorted(levels[d])
                    widest = max(display_width(segments[m]["length"]) for m in members)
                    for j, member in enumerate(members):
                        width = display_width(segments[member]["length"])
                        box[member] = {"x0": x, "x1": x + width, "y": 1.0 + 0.8 * (row + j)}
                    x += widest + PAD
                row += max(len(v) for v in levels.values())
                gap_width = max(gap_width, x - x_base)
            cursor += gap_width + 2 * PAD

    # Direct links that jump over reference segments are drawn as deletion arcs.
    arcs, inverted = [], set()
    for a, oa, b, ob, rank in links:
        if rank == 0 or a not in index or b not in index:
            continue
        if "-" in (oa, ob):
            inverted.update(n for n, o in ((a, oa), (b, ob)) if o == "-")
        elif index[b] > index[a] + 1:
            arcs.append((a, b))
        elif index[a] > index[b] + 1:
            arcs.append((b, a))
    arcs = sorted(set(arcs), key=lambda p: (index[p[0]], index[p[1]]))

    # Alternative paths that replace reference segments sit below the arcs.
    below = -1.4 - 0.4 * len(arcs)
    for k, (left, right, depth) in enumerate(bypass):
        span0 = box[ref_ids[left]]["x1"]
        span1 = box[ref_ids[right]]["x0"]
        levels = defaultdict(list)
        for seg, d in depth.items():
            levels[d].append(seg)
        total = sum(max(display_width(segments[m]["length"]) for m in v) + PAD
                    for v in levels.values()) - PAD
        x = (span0 + span1) / 2 - total / 2
        for d in sorted(levels):
            members = sorted(levels[d])
            widest = max(display_width(segments[m]["length"]) for m in members)
            for j, member in enumerate(members):
                width = display_width(segments[member]["length"])
                box[member] = {"x0": x, "x1": x + width, "y": below - 0.8 * (k + j)}
            x += widest + PAD
    return ref_ids, index, box, arcs, inverted, cursor


def carriers(alleles, segments, ref_ids, arcs, inverted):
    """Which assemblies carry each alternative segment, deletion arc and inversion."""
    seg_carriers, arc_carriers, inv_carriers = defaultdict(set), defaultdict(set), defaultdict(set)
    if alleles is None:
        return seg_carriers, arc_carriers, inv_carriers
    for row in alleles.itertuples(index=False):
        for _, name in re.findall(r"([<>])([^<>]+)", row.path):
            if name in segments and segments[name]["rank"] > 0:
                seg_carriers[name].add(row.sample)
        if row.allele_class == "deletion":
            for a, b in arcs:
                if segments[a]["offset"] + segments[a]["length"] == row.start \
                        and segments[b]["offset"] == row.end and segments[a]["chrom"] == row.chrom:
                    arc_carriers[(a, b)].add(row.sample)
        elif row.allele_class == "inversion":
            for name in inverted:
                s = segments[name]
                if s["chrom"] == row.chrom and s["offset"] == row.start \
                        and s["offset"] + s["length"] == row.end:
                    inv_carriers[name].add(row.sample)
    return seg_carriers, arc_carriers, inv_carriers


# --------------------------------------------------------------- drawing ---

def striped_box(ax, x0, x1, y, height, colours, hatch=None, edge="#333333"):
    stripe = height / max(len(colours), 1)
    for k, colour in enumerate(colours):
        ax.add_patch(Rectangle((x0, y - height / 2 + k * stripe), x1 - x0, stripe,
                               facecolor=colour, edgecolor="none", hatch=hatch, zorder=3))
    ax.add_patch(Rectangle((x0, y - height / 2), x1 - x0, height, fill=False,
                           edgecolor=edge, linewidth=0.9, zorder=4))


def draw_arc(ax, x0, x1, y, depth, colour):
    path = MplPath([(x0, y), (x0, y - depth), (x1, y - depth), (x1, y)],
                   [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4])
    ax.add_patch(PathPatch(path, fill=False, edgecolor=colour, linewidth=2.2, zorder=2))


def draw_region(segments, links, alleles, region, max_segments, output):
    ref_ids, index, box, arcs, inverted, total = build_layout(segments, links, region, max_segments)
    seg_car, arc_car, inv_car = carriers(alleles, segments, ref_ids, arcs, inverted)
    samples = sorted(alleles["sample"].unique()) if alleles is not None else []
    colour = {s: SAMPLE_COLOURS[i % len(SAMPLE_COLOURS)] for i, s in enumerate(samples)}

    ys = [p["y"] for p in box.values()]
    top = max(ys + [0.0]) + 1.0
    bottom = min(min(ys) - 0.8, -0.3 - 0.45 - 0.3 * len(arcs) - 0.6)
    fig, ax = plt.subplots(figsize=(max(9.0, min(26.0, total / 65)),
                                    max(3.0, 0.75 * (top - bottom) + 1.0)))
    height = 0.55

    for a, oa, b, ob, rank in links:
        if a not in box or b not in box or (rank > 0 and segments[a]["rank"] == 0
                                            and segments[b]["rank"] == 0):
            continue
        xa = box[a]["x1"] if oa == "+" else box[a]["x0"]
        xb = box[b]["x0"] if ob == "+" else box[b]["x1"]
        ax.plot([xa, xb], [box[a]["y"], box[b]["y"]], color="#666666", lw=1.0,
                ls="-" if rank else "--", zorder=1)

    for name, place in box.items():
        seg = segments[name]
        if seg["rank"] == 0:
            striped_box(ax, place["x0"], place["x1"], 0.0, height, [REF_COLOUR])
            label = f"{name}\n{bp(seg['length'])}"
            ax.text((place["x0"] + place["x1"]) / 2, 0.0, label, ha="center", va="center",
                    fontsize=7, zorder=5)
            if name in inverted:
                tint = [colour[s] for s in sorted(inv_car[name])] or ["#009E73"]
                striped_box(ax, place["x0"], place["x1"], height / 2 + 0.2, 0.3, tint, hatch="//")
                ax.text((place["x0"] + place["x1"]) / 2, height / 2 + 0.2 + 0.28, "inversion",
                        ha="center", fontsize=7, color="#006d4e")
        else:
            tint = [colour[s] for s in sorted(seg_car[name])] or ["#0072B2"]
            striped_box(ax, place["x0"], place["x1"], place["y"], height, tint)
            ax.text((place["x0"] + place["x1"]) / 2, place["y"] + height / 2 + 0.12,
                    f"{name}  {bp(seg['length'])}", ha="center", fontsize=7)

    for level, (a, b) in enumerate(arcs):
        x0, x1 = box[a]["x1"], box[b]["x0"]
        skipped = segments[b]["offset"] - (segments[a]["offset"] + segments[a]["length"])
        tint = [colour[s] for s in sorted(arc_car[(a, b)])] or ["#D55E00"]
        for k, c in enumerate(tint):
            draw_arc(ax, x0, x1, -height / 2, 0.45 + 0.3 * (level + k * 0.4), c)
        deepest = 0.45 + 0.3 * (level + (len(tint) - 1) * 0.4)
        ax.text((x0 + x1) / 2, -height / 2 - 0.75 * deepest - 0.22,
                f"deletion {bp(skipped)}", ha="center", fontsize=7, color="#a04000")

    handles = [Patch(facecolor=REF_COLOUR, edgecolor="#333333", label="reference path")]
    handles += [Patch(facecolor=colour[s], edgecolor="#333333", label=s) for s in samples]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8,
              title="assembly" if samples else None, frameon=False)
    ax.set_xlim(-PAD, total + PAD)
    ax.set_ylim(bottom, top)
    ax.axis("off")
    chrom, start, end = region
    where = chrom if end == float("inf") else f"{chrom}:{start}-{end}"
    ax.set_title(f"Pangenome graph, {where}   (segment width proportional to square root "
                 "of length, not to scale)", fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(output, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return len(ref_ids), len(box) - len(ref_ids), len(arcs), len(inverted)


def draw_overview(alleles, output):
    table = alleles.copy()
    table["site"] = list(zip(table["chrom"], table["start"], table["end"]))
    sites = sorted(table["site"].unique())
    samples = sorted(table["sample"].unique())
    classes = [c for c in CLASS_ORDER if c in set(table["allele_class"])]

    fig = plt.figure(figsize=(11, 8))
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 1.1], hspace=0.45, wspace=0.28)

    counts = pd.crosstab(table["sample"], table["allele_class"]).reindex(columns=classes, fill_value=0)
    ax = fig.add_subplot(grid[0, 0])
    counts.drop(columns="reference", errors="ignore").plot(
        kind="bar", stacked=True, ax=ax, edgecolor="#333333", linewidth=0.5,
        color=[CLASS_COLOURS[c] for c in classes if c != "reference"])
    ax.set_xlabel("")
    ax.set_ylabel("variant sites")
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    ax.set_title("Non-reference alleles per assembly", fontsize=10, loc="left")
    ax.tick_params(axis="x", rotation=30)
    ax.legend(frameon=False, fontsize=8)

    ax = fig.add_subplot(grid[0, 1])
    sizes = {c: table.loc[table["allele_class"] == c, "length_diff"].abs().dropna() for c in
             ("insertion", "deletion")}
    sizes = {c: v[v > 0] for c, v in sizes.items() if (v > 0).any()}
    if sizes:
        everything = pd.concat(sizes.values())
        bins = np.logspace(np.log10(everything.min() * 0.9), np.log10(everything.max() * 1.1),
                           min(25, max(5, len(everything))))
        ax.hist(list(sizes.values()), bins=bins, stacked=True, edgecolor="#333333",
                linewidth=0.5, color=[CLASS_COLOURS[c] for c in sizes], label=list(sizes))
        ax.set_xscale("log")
        nice = [m * 10 ** e for e in range(1, 9) for m in (1, 2, 5)]
        ticks = [t for t in nice if bins[0] <= t <= bins[-1]]
        ax.set_xticks(ticks, [bp(t) for t in ticks], fontsize=8)
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
        ax.legend(frameon=False, fontsize=8)
    else:
        ax.text(0.5, 0.5, "no insertions or deletions", ha="center", va="center",
                transform=ax.transAxes)
    ax.set_xlabel("length difference to reference (bp)")
    ax.set_ylabel("alleles")
    ax.set_title("Size of insertions and deletions", fontsize=10, loc="left")

    ax = fig.add_subplot(grid[1, :])
    code = {c: i for i, c in enumerate(CLASS_ORDER)}
    matrix = np.full((len(samples), len(sites)), code["missing"])
    row_of, col_of = {s: i for i, s in enumerate(samples)}, {s: i for i, s in enumerate(sites)}
    for r in table.itertuples(index=False):
        matrix[row_of[r.sample], col_of[r.site]] = code[r.allele_class]
    ax.imshow(matrix, aspect="auto", interpolation="nearest", vmin=0, vmax=len(CLASS_ORDER) - 1,
              cmap=ListedColormap([CLASS_COLOURS[c] for c in CLASS_ORDER]))
    ax.set_yticks(range(len(samples)), samples, fontsize=8)
    step = max(1, len(sites) // 12)
    ax.set_xticks(range(0, len(sites), step),
                  [f"{c}:{bp(s)}" for c, s, _ in sites[::step]], rotation=35, ha="right", fontsize=7)
    ax.set_xticks(np.arange(-0.5, len(sites), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(samples), 1), minor=True)
    if len(sites) <= 60:
        ax.grid(which="minor", color="#ffffff", linewidth=1.0)
    ax.tick_params(which="minor", length=0)
    ax.set_title(f"Allele of every assembly at {len(sites)} variant sites (ordered by position)",
                 fontsize=10, loc="left")
    ax.legend(handles=[Patch(facecolor=CLASS_COLOURS[c], edgecolor="#999999", label=c)
                       for c in CLASS_ORDER], loc="upper left", bbox_to_anchor=(1.01, 1.0),
              frameon=False, fontsize=8)
    fig.savefig(output, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return len(sites), len(samples)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gfa", required=True, type=Path, help="rGFA graph from minigraph")
    parser.add_argument("--alleles", type=Path, help="alleles.tsv from pangenome_assembly.py")
    parser.add_argument("--out", required=True, type=Path, help="output directory")
    parser.add_argument("--region", help="chrom:start-end (default: the whole first chromosome)")
    parser.add_argument("--max-segments", type=int, default=60,
                        help="refuse to draw more reference segments than this (default: 60)")
    parser.add_argument("--format", choices=["png", "svg", "pdf"], default="png")
    return parser.parse_args()


def main():
    args = parse_args()
    for path in (args.gfa, args.alleles):
        if path is not None and not path.is_file():
            sys.exit(f"Input file not found: {path}")
    segments, links = read_gfa(args.gfa)
    alleles = read_alleles(args.alleles) if args.alleles else None
    args.out.mkdir(parents=True, exist_ok=True)

    region = parse_region(args.region, segments)
    n_ref, n_alt, n_arcs, n_inv = draw_region(
        segments, links, alleles, region, args.max_segments,
        args.out / f"graph_region.{args.format}")
    print(f"graph_region.{args.format}: {n_ref} reference segments, {n_alt} alternative "
          f"segments, {n_arcs} deletion arcs, {n_inv} inverted segments")
    if alleles is not None:
        n_sites, n_samples = draw_overview(alleles, args.out / f"graph_overview.{args.format}")
        print(f"graph_overview.{args.format}: {n_sites} variant sites, {n_samples} assemblies")
    else:
        print("No --alleles given: skipped the overview figure.")


if __name__ == "__main__":
    main()