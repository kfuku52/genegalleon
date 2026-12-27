# Component balance for directional enrichment

This secondary analysis asks whether linked two-copy pairs show the
[directional timing pattern](wgd-directional-enrichment.md#timing-on-the-full-unrooted-tree)
more often than comparable unlinked pairs. It uses every eligible opportunity
and limits the influence of a physical component even when its cases have
different outcomes. The primary analysis still selects one case per component
by seed and uses its original conditional test.

## Run and inspect

Use the [directional CLI and input conventions](wgd-directional-enrichment.md#run)
with Python 3.12, NumPy and SciPy. The same command produces all comparisons.
For example, with local inputs and a fresh output path, run

~~~sh
python workflow/support/wgd_directional_enrichment.py \
  --panel panel --anchors self --gene-trees trees.zip --out directional
~~~

The diagnostic checks raw links in either gene order. It uses the same
physical components, tree opportunities and left and right daughter
directions as the [primary comparison](wgd-directional-enrichment.md#conditional-comparison).
A valid direct link identifies a case. An eligible pair without a direct
link is a control, including when the two genes belong to a larger connected
block. Pairs linked only on rejected arms remain excluded.

Read all rows of `pairs.tsv`. Work separately for each focal species within
each branch. The basic stratum is the exact pair of counts
`(opposite_species, opposite_multi)` over the observed tree. These count
species with at least one and at least two opposite-daughter tips,
respectively. The analysis uses neither `chosen` nor `--seed`. Only scoring
uses the outcome. Neither the presence nor the direction of a discordance
can change a weight.

| Branch prefix | Stratum | Score |
| --- | --- | --- |
| `balanced_` | Basic | `hit` |
| `balanced_strict_` | Identical to basic, with the same weights | `strict_hit` |
| `balanced_chrom_` | Basic plus the exact sorted chromosome pair | `hit` |

## Fractional matching

A **mixed stratum** contains at least one case and at least one control.
For each variant, discard pure strata from the matching before counting
cases per component. A component may span several mixed strata.

1. Let $k_c$ count all comparable cases in component $c$ across those strata
   in this species, branch and variant. Assign case $i$ mass $a_i=1/k_c$.
2. In stratum $h$, let $A_h=\sum_{i\in h}a_i$, let $m_h$ be the number
   of controls and set $d_h=\max(A_h,m_h)$.
3. Each case $i$ and control $j$ in $h$ receive edge weight $a_i/d_h$.
   No edges cross strata.

Case $i$ spends $a_i m_h/d_h\le a_i$, so all cases of a component together
spend at most one. Each control OG receives $A_h/d_h\le1$. A shortage of
controls can therefore leave some component mass unused. Adding chromosome
pairs to the key can change both comparability and $k_c$.

Let $H_h$ be the sum of $a_i$ for case hits and $t_h$ the number of control
hits. The following contributions sum over mixed strata. The implementation
groups controls as counts and cases by component, then sums in canonical
order. It never needs a table of all edges.

| Quantity | Contribution of stratum $h$ |
| --- | --- |
| Matched mass $M$ | $\min(A_h,m_h)$ |
| Case hit weight | $H_h m_h/d_h$ |
| Control hit weight | $A_h t_h/d_h$ |
| Case-only wins $W$ | $H_h(m_h-t_h)/d_h$ |
| Control-only wins $L$ | $(A_h-H_h)t_h/d_h$ |

Divide each hit weight by $M$ for the corresponding hit proportion. Their
difference is $(W-L)/M$. Ties contribute to $M$ and give no discordance.

For example, suppose component C has one hit in the first stratum and
one miss in the second. A separate component contributes one miss in the
first. The first stratum has one control miss and the second has one
control hit. The first gives edge weights $1/3$ and $2/3$, the second gives
$1/2$. Thus $M=3/2$, $W=1/3$, $L=1/2$ and the difference is $-1/9$.
An extra case from C without any comparable control leaves these values
unchanged.

## Evidence and branch bounds

For positive $M$ the species evidence and one-sided bound are

$$
E=\int_0^1(1+\lambda)^W(1-\lambda)^L\,d\lambda,\qquad
p=\min(1,1/E).
$$

At $W=0$ the integral is $1/(L+1)$. At $L=0$ it is
$(2^{W+1}-1)/(W+1)$. In particular, all ties give $E=p=1$ and the
species counts as available. Generally, substituting $x=(1-\lambda)/2$
gives $2^{W+L+1}B(L+1,W+1)I_{1/2}(L+1,W+1)$, with $I$ the regularized
incomplete beta function. Computation uses natural logs and scaled
quadrature around the integrand's maximum for very small tails or large
counts prone to cancellation. Fractional weights remain unrounded.

For each variant independently, multiply the smallest available species
bound within each daughter by the number available there, capped at one.
The branch bound is the larger daughter bound. This tests for enrichment
on **both** sides. Under the branch null at least one daughter is null,
so support requires passing that daughter's Bonferroni bound. The two
daughters can use different OGs. These combinations require no independence
between species or daughters.

Multiply the branch bound separately by the panel count and by `--tests`,
capping each at one. The default and minimum testing family is the number of
internal nonroot branches, including untestable branches, with a minimum of
one. Only `adjusted_p <= 0.05` gives support. With either daughter unavailable,
the branch and corrected bounds are `NA` and support is zero.

## Output

The four [existing reports](wgd-directional-enrichment.md#audit-the-four-utf-8-tsvs)
keep their original columns. `balance.tsv` has one row per
`species.tsv` row and variant. This includes unavailable species on
branches with two daughters. The fields are as follows.

* `branch_id`, `species`, `daughter`, `variant` identify a row. Variant
  names omit the final underscore of the prefix.
* `status` and `available` distinguish a test from missing input,
  structural exclusions, no cases, no controls and no mixed stratum.
* `cases`, `case_hits`, `controls`, `control_hits` and `strata` include pure
  strata. `mixed_strata`, `mixed_cases`, `mixed_controls` and `components`
  count only comparable strata, pairs and distinct case components.
* `M`, `case_hit_weight`, `control_hit_weight`, `W`, `L`, `case_rate`,
  `control_rate` and `difference` give the contrast above.
* `log_e`, `log_p` and `p` report the log evidence and the capped species
  bound on log and ordinary scales. When $M=0$, all weights are zero,
  the species is unavailable and rates, difference, log evidence and bounds
  are `NA`.

`branches.tsv` appends the three prefixed sets of `status`,
`left_available`, `right_available`, `left_p`, `right_p`, `p`, `panel_p`,
`adjusted_p` and `supported`, together with natural logs of all five bounds
(for example `balanced_log_left_p` and `balanced_log_adjusted_p`).
Use the log fields if the ordinary scale underflows to zero. Appended
counts and weights are sums over species for auditing. Evidence is always
computed within species before combining bounds.

## Why the species bound holds under a conditional sign assumption

Fix the design, including all eligibility, strata, physical classifications
and weights. Regard case components and control OGs as the two vertex
classes of a bipartite multigraph. Distinct cases can give parallel edges
between the same two vertices. The rational weights form a fractional
matching by the capacity inequalities above.

Clear denominators with a common integer $D$ and replace each edge of
weight $q$ by $Dq$ copies. Every degree is at most $D$. Bipartite multigraph
edge coloring partitions these copies into $D$ matchings, adding empty
matchings if necessary. Fix the coloring and an order within each matching
using the design alone.

**Assumption.** In any such matching, conditional on the design, discordance
indicators and earlier signs in that matching, a discordant edge has
probability at most $1/2$ of being a case win. Marginally fair signs alone
do not imply this condition.

Fix $\lambda\in[0,1]$. Give each win factor $1+\lambda$, each loss factor
$1-\lambda$ and each tie factor one. The next factor has conditional
expectation at most one. By iterating conditional expectations the product
in each matching has expectation at most one, including the empty product.
The geometric mean of those $D$ nonnegative products is exactly
$(1+\lambda)^W(1-\lambda)^L$. Their arithmetic mean bounds it above,
so its expectation is at most one **without independence across matchings**.
Integrating the nonnegative products over $\lambda$ preserves the bound.
Markov's inequality then gives $\Pr(E\ge 1/\alpha)\le\alpha$ for
$0<\alpha<1$, which justifies the capped reciprocal.

## Limits and generated controls

The sign assumption can fail through correlated controls, shared errors in
linked blocks, tree or annotation errors, or ascertainment that changes
the chance of a hit. A physical component need not capture every source
of dependence. Matching chromosome pairs only addresses differences captured
by that key. The corrections operate within a prespecified comparison and
branch family. They do not cover choosing a favorable variant or seed
after inspecting outcomes. This exploratory association makes no WGD call.

The [generated benchmark](wgd-directional-enrichment.md#generated-benchmark)
keeps the original twelve scenario streams. Its additional
`mixed_components` panel has 32 separate blocks per daughter, each with
four cases, two or three focal outcomes and at least one miss. Each
daughter has 32 controls with two focal outcomes. For each replicate
number the files are fixed across selection seeds. Compare the appended
fields in `replicates.tsv` across seeds and check each variant's tested
and supported counts and support rate among tested rows in `summary.tsv`.
These synthetic checks establish reproducibility and exercise the formulas.
They provide no estimate of empirical performance.
