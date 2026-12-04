import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

BUBBLE_COLUMNS = ["chrom", "start", "end", "n_segments", "n_paths",
                  "inversion", "min_allele_len", "max_allele_len"]


def run(command, output):
    """Run a command, writing stdout to `output` and stderr to `output`.log."""
    print("$", " ".join(map(str, command)), ">", output, flush=True)
    log = Path(f"{output}.log")
    with open(output, "w") as out, open(log, "w") as err:
        result = subprocess.run(list(map(str, command)), stdout=out, stderr=err)
    if result.returncode != 0:
        sys.exit(f"{command[0]} failed (exit {result.returncode}). See {log}")


def read_segments(gfa):
    """Return {segment: (length, stable_name, offset, rank)} from an rGFA file."""
    segments = {}
    with open(gfa) as handle:
        for line in handle:
            if not line.startswith("S\t"):
                continue
            fields = line.rstrip("\n").split("\t")
            tags = {f[:2]: f[5:] for f in fields[3:]}
            if not {"SN", "SO", "SR"} <= tags.keys():
                sys.exit("Graph lacks rGFA tags (SN, SO, SR). Was it built by minigraph?")
            length = int(tags["LN"]) if "LN" in tags else len(fields[2])
            segments[fields[1]] = (length, tags["SN"], int(tags["SO"]), int(tags["SR"]))
    return segments


def read_bubbles(path):
    rows = []
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            row = dict(zip(BUBBLE_COLUMNS, fields[:8]))
            for key in BUBBLE_COLUMNS[1:]:
                row[key] = int(row[key])
            walk = fields[11].split(",")
            row["source"], row["sink"] = walk[0], walk[-1]
            rows.append(row)
    return pd.DataFrame(rows, columns=BUBBLE_COLUMNS + ["source", "sink"])


def parse_call(path):
    """Return {(source, sink): allele or None} from `minigraph --call` output."""
    calls = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            key = (fields[3].lstrip("<>"), fields[4].lstrip("<>"))
            info = fields[5]
            if info == ".":  # the assembly does not span this bubble
                calls[key] = None
                continue
            parts = info.split(":")
            walk = re.findall(r"[<>][^<>:*]+", parts[0])
            calls[key] = {"walk": "".join(walk) or "*", "length": int(parts[1])}
    return calls


def reference_allele(bubble, segments):
    """Walk and length of the rank-0 (reference) path between source and sink."""
    inner = sorted(
        (offset, name, length)
        for name, (length, chrom, offset, rank) in segments.items()
        if rank == 0 and chrom == bubble.chrom
        and offset >= bubble.start and offset + length <= bubble.end
        and name not in (bubble.source, bubble.sink)
    )
    walk = "".join(f">{name}" for _, name, _ in inner) or "*"
    return walk, sum(length for _, _, length in inner)


def classify(walk, delta, ref_walk, segments, min_sv):
    if walk == ref_walk:
        return "reference"
    # A reversed segment that belongs to the reference indicates an inversion.
    for step in re.findall(r"<[^<>]+", walk):
        if segments.get(step[1:], (0, "", 0, 1))[3] == 0:
            return "inversion"
    if delta >= min_sv:
        return "insertion"
    if delta <= -min_sv:
        return "deletion"
    return "other"  # divergent allele of similar length


def genotype(bubbles, segments, call_files, min_sv):
    calls = {sample: parse_call(path) for sample, path in call_files.items()}
    rows = []
    for bubble in bubbles.itertuples(index=False):
        ref_walk, ref_len = reference_allele(bubble, segments)
        for sample, sample_calls in calls.items():
            allele = sample_calls.get((bubble.source, bubble.sink))
            row = {"chrom": bubble.chrom, "start": bubble.start, "end": bubble.end,
                   "sample": sample, "ref_len": ref_len, "allele_len": None,
                   "length_diff": None, "class": "missing", "path": None}
            if allele is not None:
                delta = allele["length"] - ref_len
                row.update(allele_len=allele["length"], length_diff=delta, path=allele["walk"])
                row["class"] = classify(allele["walk"], delta, ref_walk, segments, min_sv)
            rows.append(row)
    return pd.DataFrame(rows)


def plot_summary(summary, output):
    if summary.empty:
        return
    axis = summary.plot(kind="bar", stacked=True, figsize=(8, 5))
    axis.set_xlabel("Assembly")
    axis.set_ylabel("Number of bubbles")
    axis.set_title("Non-reference and missing alleles per assembly")
    axis.legend(title="Class", bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()
    plt.savefig(output, dpi=200)
    plt.close()


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference", required=True, type=Path, help="reference FASTA")
    parser.add_argument("--assemblies", required=True, nargs="+", type=Path,
                        help="assembly FASTA files, added to the graph in this order")
    parser.add_argument("--out", required=True, type=Path, help="output directory")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--min-sv", type=int, default=50,
                        help="minimum length difference for insertion/deletion (default: 50)")
    parser.add_argument("--graph-args", default="",
                        help="extra minigraph options, e.g. '-l10k' for very small test data")
    parser.add_argument("--minigraph", default="minigraph")
    parser.add_argument("--gfatools", default="gfatools")
    return parser.parse_args()


def main():
    args = parse_args()
    for tool in (args.minigraph, args.gfatools):
        if shutil.which(tool) is None:
            sys.exit(f"Executable not found: {tool}")
    for path in [args.reference, *args.assemblies]:
        if not path.is_file():
            sys.exit(f"Input file not found: {path}")
    samples = [re.sub(r"\.(fa|fna|fasta)(\.gz)?$", "", p.name) for p in args.assemblies]
    if len(set(samples)) != len(samples):
        sys.exit("Assembly file names must be unique.")

    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "calls").mkdir(exist_ok=True)
    extra = args.graph_args.split()

    graph = args.out / "pangenome.gfa"
    run([args.minigraph, "-cxggs", *extra, "-t", args.threads,
         args.reference, *args.assemblies], graph)

    bed = args.out / "bubbles.bed"
    run([args.gfatools, "bubble", graph], bed)
    segments = read_segments(graph)
    bubbles = read_bubbles(bed)
    bubbles.to_csv(args.out / "bubbles.tsv", sep="\t", index=False)
    if bubbles.empty:
        print("No bubbles found: the graph contains no variation at this resolution.")
        return

    call_files = {}
    for sample, assembly in zip(samples, args.assemblies):
        call_files[sample] = args.out / "calls" / f"{sample}.bed"
        run([args.minigraph, "-cxasm", "--call", *extra, "-t", args.threads,
             graph, assembly], call_files[sample])

    alleles = genotype(bubbles, segments, call_files, args.min_sv)
    alleles.to_csv(args.out / "alleles.tsv", sep="\t", index=False)
    summary = pd.crosstab(alleles["sample"], alleles["class"])
    summary.to_csv(args.out / "summary.tsv", sep="\t")
    plot_summary(summary.drop(columns="reference", errors="ignore"),
                 args.out / "summary.png")
    print(f"\n{len(bubbles)} bubbles\n{summary.to_string()}\nResults: {args.out}")


if __name__ == "__main__":
    main()