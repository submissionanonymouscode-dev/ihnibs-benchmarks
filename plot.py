# usage: python3 plot.py results.txt
# reads the output of ./bench and writes four graphs (pdf + png):
#   fig_single_issuer, fig_single_issuer_sizes  (BBS-NIBS vs PS-NIBS)
#   fig_ihnibs, fig_ihnibs_sizes                (IH-NIBS vs n)
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
TEXT, GRID = "#191919", "#e5e5e5"
OPS = ["KeyGen", "RKeyGen", "Issue", "Obtain", "Verify"]
SIZES = ["Issuer pk", "Issuer sk", "Verif. key", "Presig", "Signature"]


def read_table(path, title):
    """reads the table under the line starting with title (times or sizes; both have 7 columns)
    returns {scheme: [(issuers, [5 values]), ...]}"""
    rows, in_table = {}, False
    for line in open(path):
        if line.startswith(title):
            in_table = True
            continue
        if not in_table:
            continue
        parts = line.split()
        if not parts or parts[0] == "scheme":
            continue
        if len(parts) != 7:
            break  # end of the table
        rows.setdefault(parts[0], []).append((int(parts[1]), [float(x) for x in parts[2:]]))
    return rows


def style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_color("#999999")
    ax.spines["bottom"].set_color("#999999")
    ax.tick_params(colors=TEXT, labelsize=9)
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def single_issuer(rows, labels, ylabel, title, name, fmt):
    bbs, ps = rows["BBS-NIBS"][0][1], rows["PS-NIBS"][0][1]
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    width, gap = 0.36, 0.02
    xs = range(len(labels))
    for offset, vals, color, scheme in ((-1, bbs, BLUE, "BBS-NIBS"), (1, ps, ORANGE, "PS-NIBS")):
        pos = [x + offset * (width + gap) / 2 for x in xs]
        bars = ax.bar(pos, vals, width, color=color, label=scheme)
        for b, v in zip(bars, vals):
            ax.annotate(fmt.format(v), (b.get_x() + b.get_width() / 2, v), xytext=(0, 2),
                        textcoords="offset points", ha="center", va="bottom", fontsize=7, color=TEXT)
    ax.set_xticks(list(xs))
    ax.set_xticklabels(labels)
    ax.set_ylabel(ylabel, color=TEXT)
    ax.set_title(title, color=TEXT, fontsize=10)
    ax.legend(frameon=False, fontsize=9)
    style(ax)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{name}.{ext}", dpi=200)
    plt.close(fig)


def ihnibs(rows):
    data = sorted(rows["IH-NIBS"])
    ns = [n for n, _ in data]
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    # Obtain and Verify are almost equal, so Verify is dashed with hollow markers to stay visible
    lines = ((3, BLUE, "o", "-", BLUE), (4, ORANGE, "s", "--", "white"), (2, AQUA, "^", "-", AQUA))
    for idx, color, marker, ls, face in lines:
        ax.plot(ns, [v[idx] for _, v in data], color=color, marker=marker, markersize=6, linewidth=2,
                linestyle=ls, markerfacecolor=face, markeredgewidth=1.5, label=OPS[idx])
    ax.set_xticks([n for n in ns if n == 1 or n >= 16])
    ax.set_xlim(0, max(ns) * 1.04)
    ax.set_xlabel("Number of issuers n", color=TEXT)
    ax.set_ylabel("Time (ms)", color=TEXT)
    ax.set_ylim(bottom=0)
    ax.set_title("BBSIH-NIBS running time vs. issuer-set size", color=TEXT, fontsize=10)
    ax.legend(frameon=False, fontsize=9)
    style(ax)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"fig_ihnibs.{ext}", dpi=200)
    plt.close(fig)


def ihnibs_sizes(rows):
    data = sorted(rows["IH-NIBS"])
    ns = [n for n, _ in data]
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    # issuer pk / sk do not depend on n and are left out; presig is flat
    lines = ((2, BLUE, "o"), (4, ORANGE, "s"), (3, AQUA, "^"))
    for idx, color, marker in lines:
        ax.plot(ns, [v[idx] for _, v in data], color=color, marker=marker, markersize=6, linewidth=2,
                label=SIZES[idx])
    ax.set_xticks([n for n in ns if n == 1 or n >= 16])
    ax.set_xlim(0, max(ns) * 1.04)
    ax.set_xlabel("Number of issuers n", color=TEXT)
    ax.set_ylabel("Size (bytes)", color=TEXT)
    ax.set_ylim(bottom=0)
    ax.set_title("BBSIH-NIBS sizes with respect to issuer-set size", color=TEXT, fontsize=10)
    ax.legend(frameon=False, fontsize=9)
    style(ax)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"fig_ihnibs_sizes.{ext}", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python3 plot.py results.txt")
    times = read_table(sys.argv[1], "times (ms)")
    sizes = read_table(sys.argv[1], "sizes (bytes)")
    single_issuer(times, OPS, "Time (ms)", "Running time per algorithm", "fig_single_issuer",
                  "{:.3f}")
    single_issuer(sizes, SIZES, "Size (bytes)", "Key and signature sizes",
                  "fig_single_issuer_sizes", "{:.0f}")
    ihnibs(times)
    ihnibs_sizes(sizes)
    print("wrote fig_single_issuer, fig_single_issuer_sizes, fig_ihnibs, fig_ihnibs_sizes (.pdf and .png)")
    