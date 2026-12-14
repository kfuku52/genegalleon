"""Render the branchwise gene-count scan as a tree and a ranked bar chart."""

from decimal import Decimal

COUNT_SCAN_PLOTS = ("wgd_count_scan.pdf", "wgd_count_scan.png")

INK = "#142C32"
SLATE = "#526168"
MODEL_COLORS = {
    "pulse": "#086DCE",
    "burst": "#A94F24",
    "background": SLATE,
    "tie": "#715590",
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
    joint = "joint_selected" in rows[0]
    events = {}
    for row in rows:
        node = by_clade.get(row["species_event_id"])
        if node is None or node in events:
            raise ValueError("Count candidates must map uniquely to non-root species branches")
        if joint:
            selected = row["joint_selected"] == "True"
            model = "pulse" if selected else "background"
            retention = float(row["joint_retention"]) if selected else 0.
            gap = float(row["joint_removal_delta_marginal_aic"]) if selected else 0.
            gain = gap + 2 if selected else 0.
        else:
            model, gap = compare_count_models(row)
            retention = float(row["retention"])
            gain = float(row["likelihood_ratio_statistic"])
        if not 0 <= retention <= 1:
            raise ValueError("Invalid retention in the WGD count scan")
        events[node] = {
            "branch_id": int(row["branch_id"]),
            "likelihood_ratio_statistic": gain,
            "retention": retention,
            "model": model,
            "gap": gap,
        }
    ranked = sorted(events, key=lambda node: (-events[node]["likelihood_ratio_statistic"], events[node]["branch_id"]))
    top = [node for node in ranked if not joint or events[node]["model"] == "pulse"][:10]
    top_nodes = set(top)

    relaxed = rows[0].get("comparison") == "relaxed-background-vs-pulse"
    pulse_count = sum(data["model"] == "pulse" for data in events.values())
    height_tree = max(2.15, .18 * len(leaves))
    height_bars = .195 * max(2 if joint else 1, len(top))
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
    criterion = "marginal AIC" if relaxed else "AIC"
    heading = (f"{genome_event} pulses retained by joint selection" if joint else
               f"Branches favoring a {genome_event} pulse by {criterion}")
    text(.092, .87, heading, size=9.4, weight="bold")
    pulse_color = MODEL_COLORS["pulse"]
    pulse_size = 6.2
    handle = Line2D([], [], ls="", marker="o", ms=pulse_size, color=pulse_color,
                    label=f"{genome_event} pulse ({pulse_count:,})")
    fig.legend(handles=[handle], loc="upper left", bbox_to_anchor=(.089, 1 - .97 / height),
               frameon=False, fontsize=7.5, handlelength=1, handletextpad=.42, borderaxespad=0)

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
        if node not in events or events[node]["model"] != "pulse":
            continue
        marker_x = (x[node] + x[node.up]) / 2
        ax.plot(marker_x, y[node], ls="", marker="o", ms=pulse_size,
                mec="white", mew=.7, mfc=pulse_color, zorder=3)
        if node in top_nodes and not node.is_leaf:
            ax.annotate(f"B{events[node]['branch_id']}", (marker_x, y[node]), xytext=(0, 4),
                        textcoords="offset points", ha="center", va="bottom", size=6.7,
                        bbox={"facecolor": "white", "edgecolor": "none", "pad": .35}, zorder=5)
    for node, name in leaf_names.items():
        ax.annotate(name, (x[node], y[node]), xytext=(4, 0), textcoords="offset points",
                    va="center", size=7.7, style="italic")
    text(.092, tree_bottom + .20, "Circles mark branch midpoints. Branch labels match the ranking below.",
         size=7.4, color=SLATE)
    text(.055, tree_bottom + .51, "B", size=10.6, weight="bold")
    likelihood = "marginal likelihood" if relaxed else "likelihood"
    ranking_title = "Ten largest" if len(top) == 10 else "Branchwise"
    heading = ("Support for each pulse given the other retained pulses" if joint else
               f"{ranking_title} {genome_event} {likelihood} gains over background")
    text(.092, tree_bottom + .51, heading,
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
        bars.barh(ordinate, data["likelihood_ratio_statistic"], color=MODEL_COLORS[data["model"]],
                  height=.49, zorder=2)
        text(.857, ypos, f"{data['retention']:.1%}", size=7.6, va="center", ha="right")
        gap = data["gap"]
        gap_label = "<0.1" if 0 < gap < .1 else f"{gap:,.1f}"
        text(.962, ypos, gap_label, size=7.6, va="center", ha="right")
    largest = max((events[node]["likelihood_ratio_statistic"] for node in top), default=0.)
    if not top:
        bars.set_visible(False)
        text(.106, bars_top + .20, "No pulse was retained", size=8, color=SLATE)
    bars.set(xlim=(0, 1.09 * largest if largest > 0 else 1), ylim=(-.5, len(top) - .5), yticks=[])
    bars.xaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=2))
    bars.xaxis.set_major_formatter(StrMethodFormatter("{x:,.3g}" if 0 < largest < 4 else "{x:,.0f}"))
    bars.tick_params(axis="x", labelsize=7.2, width=.5, length=2.5, pad=1.8, colors=SLATE)
    bars.grid(axis="x", lw=.5, color="#DEE6E5", zorder=0)
    for side in ("right", "left", "top"):
        bars.spines[side].set_visible(False)
    bars.spines["bottom"].set_color("#94A2A4")

    score = "marginal log likelihood" if relaxed else "log likelihood"
    score_note = ("2Δℓ = twice the decrease in marginal log likelihood after removing one pulse." if joint else
                  f"2Δℓ = 2 × ({score} of {genome_event} - that of the background).")
    gap_note = ("AIC gap is the marginal AIC increase after removal and refitting." if joint else
                "Bar color marks the lowest AIC. The AIC gap is the difference between the two lowest AICs.")
    text(.058, bars_bottom + .32, score_note, size=7.4, color=SLATE)
    text(.058, bars_bottom + .48, gap_note, size=7.4, color=SLATE)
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
