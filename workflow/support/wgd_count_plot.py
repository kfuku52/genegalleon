"""Render the branchwise gene-count scan as a tree and a ranked bar chart."""

from collections import Counter
from decimal import Decimal

COUNT_SCAN_PLOTS = ("wgd_count_scan.pdf", "wgd_count_scan.png")

INK = "#142C32"
SLATE = "#526168"
STYLES = {
    "pulse": ("#006B69", "o"),
    "burst": ("#A94F24", "s"),
    "background": (SLATE, "D"),
    "tie": ("#715590", "X"),
}


def compare_count_models(row):
    """Return the lowest-AIC model and its margin over the runner-up."""
    # Use the reported contrasts to avoid subtracting rounded, large log likelihoods.
    # NWKIT fits one extra retention parameter per fixed pulse location.
    if row.get("comparison") == "relaxed-background-vs-pulse":
        delta = Decimal(row["delta_marginal_aic"])
        if not delta.is_finite():
            raise ValueError("Invalid marginal AIC in the WGD count scan")
        winner = "background" if delta > 0 else "pulse" if delta < 0 else "tie"
        return winner, float(abs(delta))
    gain = Decimal(row["likelihood_ratio_statistic"])
    burst = Decimal(row["burst_minus_event_aic"])
    if not gain.is_finite() or gain < 0 or not burst.is_finite():
        raise ValueError("Invalid likelihood gain or AIC in the WGD count scan")
    relative_aic = {"background": gain - 2, "pulse": 0, "burst": burst}
    best, second, _ = sorted(relative_aic, key=relative_aic.get)
    gap = relative_aic[second] - relative_aic[best]
    return (best if gap else "tie"), float(gap)


def tree_layout(tree):
    nodes = list(tree.traverse("preorder"))
    leaves = list(tree.leaves())
    x = {tree: 0.0}
    for node in nodes[1:]:
        x[node] = x[node.up] + node.dist
    y = {node: len(leaves) - i - 1 for i, node in enumerate(leaves)}
    for node in reversed(nodes):
        if not node.is_leaf:
            children = [y[child] for child in node.children]
            y[node] = (min(children) + max(children)) / 2
    return nodes, leaves, x, y


def branch_label(node, branch):
    if node.is_leaf:
        return node.name.replace("_", " ")
    taxa = list(node.leaf_names())
    genera = list(dict.fromkeys(taxon.split("_", 1)[0] for taxon in taxa))
    name = " + ".join(genera) if len(taxa) == len(genera) <= 3 else f"{len(taxa)}-species clade"
    return f"B{branch}  {name}"


def plot_count_scan(rows, output, tree, *, copy_number_cap=0, copy_number_cap_mode="clip"):
    from matplotlib import pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter
    from nwkit.clade_index import CladeIndex

    nodes, leaves, x, y = tree_layout(tree)
    clades = CladeIndex(tree)
    by_clade = {clades.clade_id_for_node(node): node for node in nodes[1:]}
    events = {}
    for row in rows:
        node = by_clade.get(row["species_event_id"])
        if node is None or node in events:
            raise ValueError("Count candidates must map uniquely to non-root species branches")
        model, gap = compare_count_models(row)
        retention = float(row["retention"])
        if not 0 <= retention <= 1:
            raise ValueError("Invalid retention in the WGD count scan")
        events[node] = {
            "branch_id": int(row["branch_id"]),
            "likelihood_ratio_statistic": float(row["likelihood_ratio_statistic"]),
            "retention": retention,
            "model": model,
            "gap": gap,
        }
    ranked = sorted(events, key=lambda node: (-events[node]["likelihood_ratio_statistic"], events[node]["branch_id"]))
    top = ranked[:10]
    top_nodes = set(top)

    relaxed = rows[0].get("comparison") == "relaxed-background-vs-pulse"
    counts = Counter(data["model"] for data in events.values())
    height_tree = max(2.15, .18 * len(leaves))
    height_bars = .195 * len(top)
    height = 2.97 + height_tree + height_bars
    width = 7.2
    fig = plt.figure(figsize=(width, height), facecolor="white")

    def text(xpos, inches, content, *, color=INK, **style):
        return fig.text(xpos, 1 - inches / height, content, color=color, **style)

    genome_event = "WGD" if int(rows[0]["multiplicity"]) == 2 else "WGM"
    title = "Whole-genome duplication" if genome_event == "WGD" else "Whole-genome multiplication"
    text(.055, .28, f"{title} scan across {len(events):,} branches", size=13, weight="bold")
    bootstrap = int(rows[0]["num_bootstrap"])
    details = [f"{len(leaves):,} species", f"{int(rows[0]['num_families']):,} orthogroups"]
    if copy_number_cap:
        label = "Right-censored at" if copy_number_cap_mode == "censored" else "Copy counts capped at"
        details.append(f"{label} {copy_number_cap:,}")
    details.append(f"{bootstrap:,} bootstrap replicates" if bootstrap else "No bootstrap")
    text(.055, .55, "  ·  ".join(details), size=8, color=SLATE)

    text(.055, .87, "A", size=10.6, weight="bold")
    text(.092, .87, "Model with the lowest marginal AIC" if relaxed else "Model with the lowest AIC on each branch", size=9.4, weight="bold")
    labels = {"pulse": f"{genome_event} pulse", "burst": "Branch burst", "background": "Background"}
    if relaxed:
        labels.pop("burst")
    if counts["tie"]:
        labels["tie"] = "Tied minimum"
    handles = [
        Line2D([], [], ls="", marker=STYLES[model][1], ms=4.8, color=STYLES[model][0],
               label=f"{label} ({counts[model]:,})")
        for model, label in labels.items()
    ]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.089, 1 - .97 / height), ncol=len(handles),
               frameon=False, fontsize=7.5, handlelength=1, handletextpad=.42, columnspacing=1.5, borderaxespad=0)

    tree_bottom = 1.25 + height_tree
    ax = fig.add_axes([.064, 1 - tree_bottom / height, .89, height_tree / height])
    ax.set_axis_off()
    leaf_names = {leaf: leaf.name.replace("_", " ") for leaf in leaves}
    tree_height = max(x.values())
    name_space = min(.42, max(.20, .065 + .010 * max(map(len, leaf_names.values()))))
    ax.set(xlim=(-.018 * tree_height, tree_height / (1 - name_space)), ylim=(-.65, len(leaves) - .15))
    for node in nodes:
        if not node.is_leaf:
            children = [y[child] for child in node.children]
            ax.plot([x[node], x[node]], [min(children), max(children)], color=SLATE, lw=.8)
        if node is tree:
            continue
        ax.plot([x[node.up], x[node]], [y[node], y[node]], color=SLATE, lw=.85, solid_capstyle="round")
        if node not in events:
            continue
        marker_x = (x[node] + x[node.up]) / 2
        color, shape = STYLES[events[node]["model"]]
        ax.plot(marker_x, y[node], ls="", marker=shape, ms=4.8, mec="white", mew=.5, mfc=color, zorder=3)
        if node in top_nodes and not node.is_leaf:
            ax.annotate(f"B{events[node]['branch_id']}", (marker_x, y[node]), xytext=(0, 4),
                        textcoords="offset points", ha="center", va="bottom", size=6.7,
                        bbox={"facecolor": "white", "edgecolor": "none", "pad": .35}, zorder=5)
    for node, name in leaf_names.items():
        ax.annotate(name, (x[node], y[node]), xytext=(4, 0), textcoords="offset points",
                    va="center", size=7.7, style="italic")
    text(.092, tree_bottom + .20, "Symbols mark branch midpoints. Internal branches use the same IDs in both panels.",
         size=7.4, color=SLATE)
    text(.055, tree_bottom + .51, "B", size=10.6, weight="bold")
    likelihood = "marginal likelihood" if relaxed else "likelihood"
    ranking_title = "Ten largest" if len(top) == 10 else "Branchwise"
    text(.092, tree_bottom + .51, f"{ranking_title} {genome_event} {likelihood} gains over background",
         size=9.4, weight="bold")

    bars_top = tree_bottom + .86
    bars_bottom = bars_top + height_bars
    left = .517
    bars = fig.add_axes([left, 1 - bars_bottom / height, .241, height_bars / height])
    for xpos, name in ((.058, "Rank"), (.106, "Branch"), (left, "Likelihood gain (2Δℓ)")):
        text(xpos, bars_top - .11, name, size=7.6, weight="bold")
    for xpos, name in ((.857, "Retention"), (.962, "AIC gap")):
        text(xpos, bars_top - .11, name, size=7.6, weight="bold", ha="right")
    labels = []
    for i, node in enumerate(top):
        data = events[node]
        ordinate = len(top) - i - 1
        ypos = bars_top + height_bars * (i + .5) / len(top)
        text(.087, ypos, str(i + 1), size=7.6, va="center", ha="right")
        label = text(.106, ypos, branch_label(node, data["branch_id"]), size=7.6, va="center",
                     style="italic" if node.is_leaf else "normal")
        labels.append((label, node, data["branch_id"]))
        bars.barh(ordinate, data["likelihood_ratio_statistic"], color=STYLES[data["model"]][0],
                  height=.49, zorder=2)
        text(.857, ypos, f"{data['retention']:.1%}", size=7.6, va="center", ha="right")
        gap = data["gap"]
        gap_label = "<0.1" if 0 < gap < .1 else f"{gap:,.1f}"
        text(.962, ypos, gap_label, size=7.6, va="center", ha="right")
    largest = max(events[node]["likelihood_ratio_statistic"] for node in top)
    bars.set(xlim=(0, 1.09 * largest if largest > 0 else 1), ylim=(-.5, len(top) - .5), yticks=[])
    bars.xaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=2))
    bars.xaxis.set_major_formatter(StrMethodFormatter("{x:,.3g}" if 0 < largest < 4 else "{x:,.0f}"))
    bars.tick_params(axis="x", labelsize=7.2, width=.5, length=2.5, pad=1.8, colors=SLATE)
    bars.grid(axis="x", lw=.5, color="#DEE6E5", zorder=0)
    for side in ("right", "left", "top"):
        bars.spines[side].set_visible(False)
    bars.spines["bottom"].set_color("#94A2A4")

    score = "marginal log likelihood" if relaxed else "log likelihood"
    text(.058, bars_bottom + .32, f"2Δℓ = 2 × ({score} of {genome_event} - that of the background).",
         size=7.4, color=SLATE)
    text(.058, bars_bottom + .48, "Bar color marks the lowest AIC. The AIC gap is the difference between the two lowest AICs.",
         size=7.4, color=SLATE)
    text(.058, bars_bottom + .64, "Retention is the fitted fraction of additional copies retained at the event.",
         size=7.4, color=SLATE)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for label, node, branch in labels:
        extent = label.get_window_extent(renderer)
        available = fig.bbox.width * (left - .012) - extent.x0
        if extent.width > available:
            size = label.get_fontsize() * available / extent.width
            if size >= 7.0:
                label.set_fontsize(size)
            else:
                label.set_text(f"B{branch}" if node.is_leaf else f"B{branch}  {len(list(node.leaf_names()))}-species clade")
    with plt.rc_context({"pdf.fonttype": 42}):
        for name in COUNT_SCAN_PLOTS:
            fig.savefig(output / name, dpi=200)
    plt.close(fig)
    return COUNT_SCAN_PLOTS
