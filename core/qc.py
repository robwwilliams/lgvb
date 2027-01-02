#
# qc.py - The checks a trait and its locus go through before anyone believes the locus: strains, outliers, scale, thresholds, one strain
#
# Written by Claude (Fable 5.2) for Rob Williams, 1 January 2027.
# Rob Williams, 1 January 2027: "there needs to be an almost obligator QC step to prevent newbies from making mistakes having to do
# with outliers, transforms, thresholds of significance". So the page shows this check with every trait it shows, and it cannot be
# turned off; "python3 serve.py qc" writes the same check of every locus to a file, for a paper's supplement.
#
#   The model. A trait is one value a strain (a strain mean). At a pattern (a stretch over which no strain switches haplotype) the
#   strains divide by the haplotype they carry: the first founder's or the second's; a strain with neither, or with no value, is
#   left out. The score is the simple regression of the values on that division:
#       r2 = variance between the two groups / total variance ;  LOD = -(n / 2) log10(1 - r2)
#       A perfect fit (each haplotype has one value only, as for a Mendelian trait) has r2 = 1, and this LOD then has no upper limit.
#       The check gives no LOD for it: see perfectFit. The page writes "a perfect fit (no LOD)".
#   with no correction for kinship. It is the page's own LOD. It is a guide, and no substitute for mapping with a mixed model.
#   The checks, each with the number that trips it (all in the settings below, all Claude's choices for Rob Williams to overrule):
#   1. Strains. Fewer than FEW_STRAINS with a value: only large effects can be seen, and the effect at a chosen peak is too large.
#      Fewer than SMALL_GROUP strains on one side of the locus: one strain can make or break it.
#   2. Outliers. A strain whose value lies more than OUTLIER_Z robust standard deviations from the median (0.6745 times the
#      distance, over the median absolute deviation). Over all strains: but if more than a tenth of the strains are "outliers",
#      the trait has two clusters, as one strong locus gives, and that is said instead. Inside its own group at the locus: a
#      strain counts only if it also lies at least HALFWAY of the way to the other group, or as far on the other side. And
#      where the locus splits the strains well (r2 of SPLIT or more) and no more than MISFITS strains are nearer the other
#      group's median than their own, those strains are named, with whether each lies among the other group's values or
#      between the two groups. (More than MISFITS is two groups that overlap, which is no news.) This also catches a trait
#      scored as 0 and 1, where half the values are the same and the robust z says nothing.
#   3. Scale. The LOD at the locus as given, as log2 (log2 of value + 1 if there are zeros) and as square root: if these differ
#      by DEPENDS or more, and by a QUARTER of the LOD as given or on one of them the locus no longer passes its test, the result
#      rests on the choice of scale. (The second half was added on 1 January 2027 after the BXD family's coat color, whose LOD at
#      Tyrp1 is 43 to 49 on every scale: a spread of 6 there changes nothing.) And on ranks, which no extreme value can sway: ranks cap the
#      LOD of a clean split, so they count only if on ranks the locus no longer passes its test. Advice on the scale: where the
#      trait has standard errors and the strain means span a factor of SPAN or more, from the slope of log2(SE) on log2(mean)
#      over the strains, if the two go together (correlation FIT or more): near 1, log2; near 0.5, square root; near 0, as
#      given (Rob Williams, 25 December 2026, of this rule: an idea he liked, and "I prefer log2"); else from the skewness.
#      A trait whose units say it is transformed already (log, z scores, ranks) gets no advice.
#   Rules 2 and 3 were tightened on 1 January 2027 after the first run on the ten traits of the HXB/BXH loci: every strain of
#   the smaller group of Cd36 expression was called an outlier, ranks were read as a scale like the others, and a slope was
#   taken from array data that span a few percent. A check that cries wolf is not read.
#   4. Thresholds. Genome-wide: the values are dealt anew to the strains PERMUTATIONS times (seed SEED), and each time the highest
#      LOD over every pattern is kept; the LOD that 5% of those reach is the threshold for "significant", and the one that 63%
#      reach for "suggestive" (one false peak expected in a scan). A gene's own expression at the gene's own place is ONE test
#      that was chosen before looking, so no genome-wide threshold applies: -log10 P of CIS_LOGP or more is enough (Rob
#      Williams, 14 December 2026: a cis effect "is a point-wise test"). The locus says which kind it is (column test of loci.tsv).
#   5. One strain. The LOD at the locus with each strain left out in turn. If the lowest is DEPENDS or more under the LOD of
#      all strains, or falls under the threshold, the locus rests on that strain.
#   6. The peak. If the trait's highest LOD in the genome is somewhere else (farther than NEAR and higher by ELSEWHERE or
#      more), the locus is not the trait's best locus, and the report says where that is.
#   What no check here can see: how many traits were looked at before this one was chosen (say so in the paper); batch, sex, age
#   and litter; a strain whose animals were not the strain they were labeled as; and relatedness among strains, for which the
#   trait should be mapped with a mixed model (GEMMA in GeneNetwork) before a locus is claimed.
#   (Dijkstra said of testing programs that it can show the presence of bugs and never their absence. So with this check and a
#   locus: it can show that something is wrong with one, and never that nothing is.)
#
# The sentences are written for readers whose first language is not English (Rob Williams, 1 January 2027: "We have to consider non-English
# speakers at all times"): short sentences, standard terms (permutation, outlier, threshold), no figures of speech.
#
# Standard library only. Nothing of one family is written here: the two founders' letters and the patterns come from the caller.
# If numpy is there it is used for the deals, which then take a fraction of a second for a family of any size; the deals and the formula
# are the same, so the thresholds are the same. Without numpy a large family (some 200 strains, 7,000 patterns) would take minutes for
# 1,000 deals, so it gets the first PERMUTATIONS_HEAVY of them, and the check says so.
#
import math, random
try: import numpy
except ImportError: numpy = None

# ---- Settings ----------------------------------------------------------------------------------------------------------------------------
PERMUTATIONS, SEED = 1000, 20270101
PERMUTATIONS_HEAVY, HEAVY = 200, 60_000                                                 # without numpy: the deals given to a family whose patterns times strains make more work than HEAVY table look-ups a deal
MIN_GROUP = 2                                                                           # strains on each side for a LOD, as on the page
FEW_STRAINS, SMALL_GROUP = 20, 4
OUTLIER_Z, HALFWAY, SPLIT, MISFITS = 3.5, 0.5, 0.5, 2                                                           # Iglewicz and Hoaglin's usual limit for the robust z; and how far toward the other group a strain must lie to count inside its own
DEPENDS, QUARTER = 1.5, 0.25                                                                         # LOD: a drop of this much with one strain left out, or a spread of this much over the scales
SKEWED = 1.0
CIS_LOGP = 2.0
ELSEWHERE, NEAR = 1.0, 5_000_000
SLOPE_LOG, SLOPE_ROOT, SLOPE_STRAINS = 0.75, 0.25, 10                                   # the slope of log2(SE) on log2(mean): at or over the first, log2; at or over the second, square root; from this many strains
SPAN, FIT = 2.0, 0.5                                                                    # the slope is read only if the strain means span this factor and log2(SE) goes with log2(mean) at this correlation or more
TRANSFORMED = ("log", "2z", "z score", "z-score", "rank", "normalized", "normalised")   # units that say the values are transformed already


PERFECT = 1 - 1e-9                                                                      # a share of variance at or above this is a perfect fit


def lodOf(high, low):
    """The LOD of two groups of values, with the numbers behind it; None with fewer than MIN_GROUP on a side."""
    n_h, n_l = len(high), len(low)
    if n_h < MIN_GROUP or n_l < MIN_GROUP: return None
    n = n_h + n_l
    mean_h, mean_l = sum(high) / n_h, sum(low) / n_l
    mean = (sum(high) + sum(low)) / n
    between = n_h * (mean_h - mean) ** 2 + n_l * (mean_l - mean) ** 2
    total = sum((value - mean) ** 2 for value in high) + sum((value - mean) ** 2 for value in low)
    r2 = min(between / total, 1 - 1e-12) if total > 0 else 0.0
    perfect = total > 0 and between / total >= PERFECT                                 # each haplotype has one value only: a Mendelian trait with no strain out of place
    return {"n": n, "n_first": n_h, "n_second": n_l, "mean_first": mean_h, "mean_second": mean_l, "r2": r2, "lod": -n / 2 * math.log10(1 - r2), "perfect": perfect}


def incompleteBeta(a, b, x):
    """The regularized incomplete beta function I_x(a, b), by Lentz's continued fraction."""
    if x <= 0: return 0.0
    if x >= 1: return 1.0
    front = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x))
    if x > (a + 1) / (a + b + 2): return 1 - incompleteBeta(b, a, 1 - x)
    tiny = 1e-300
    c, d = 1.0, 1 - (a + b) * x / (a + 1)
    d = 1 / (d if abs(d) > tiny else tiny)
    result = d
    for m in range(1, 400):
        for numerator in (m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m)), -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))):
            d = 1 + numerator * d; d = 1 / (d if abs(d) > tiny else tiny)
            c = 1 + numerator / c; c = c if abs(c) > tiny else tiny
            step = d * c; result *= step
        if abs(step - 1) < 1e-14: break
    return front * result / a


def minusLogP(r2, n):
    """-log10 of the two-sided P of a difference between two groups that explains r2 of the variance among n values (t test, n - 2 df)."""
    if n < 3 or r2 <= 0: return 0.0
    p = incompleteBeta((n - 2) / 2, 0.5, 1 - r2)                                        # P(t beyond) = I at df / (df + t2), and df / (df + t2) is 1 - r2
    return -math.log10(p) if p > 0 else 300.0


def robustZ(values):
    """Each value's distance from the median in robust standard deviations; zeros if half the values are the same."""
    ordered = sorted(values); n = len(ordered)
    median = (ordered[(n - 1) // 2] + ordered[n // 2]) / 2
    apart = sorted(abs(value - median) for value in values)
    mad = (apart[(n - 1) // 2] + apart[n // 2]) / 2
    return [0.6745 * (value - median) / mad if mad > 0 else 0.0 for value in values]


def skewness(values):
    n = len(values); mean = sum(values) / n
    second = sum((value - mean) ** 2 for value in values) / n
    return sum((value - mean) ** 3 for value in values) / n / second ** 1.5 if second > 0 else 0.0


def ranks(values):
    """Ranks from 1, ties sharing their mean rank."""
    order = sorted(range(len(values)), key=lambda index: values[index])
    result, at = [0.0] * len(values), 0
    while at < len(order):
        end = at
        while end + 1 < len(order) and values[order[end + 1]] == values[order[at]]: end += 1
        for index in order[at:end + 1]: result[index] = (at + end) / 2 + 1
        at = end + 1
    return result


def transformed(units):
    return any(word in (units or "").lower() for word in TRANSFORMED)


def scales(values, units):
    """The trait on each scale that makes sense for it: name -> values, in the order of the strains given. Ranks are always there."""
    found = {"as given": list(values)}
    if not transformed(units):
        if min(values) > 0: found["log2"] = [math.log2(value) for value in values]
        elif min(values) == 0: found["log2 of value + 1"] = [math.log2(value + 1) for value in values]
        if min(values) >= 0: found["square root"] = [math.sqrt(value) for value in values]
    found["ranks"] = ranks(values)
    return found


def scaleAdvice(trait, names, values):
    """Which scale to use, and why, in words; ("", reason) where there is nothing to advise."""
    if transformed(trait.get("units")): return "", "the values are already transformed (%s)" % trait["units"]
    pairs = [(values[index], (trait.get("se") or {}).get(name)) for index, name in enumerate(names)]
    pairs = [(value, se) for value, se in pairs if se is not None and se > 0 and value > 0]
    skew = skewness(values)
    if len(pairs) >= SLOPE_STRAINS and max(value for value, _se in pairs) >= SPAN * min(value for value, _se in pairs):
        xs, ys = [math.log2(value) for value, _se in pairs], [math.log2(se) for _value, se in pairs]
        mean_x, mean_y = sum(xs) / len(xs), sum(ys) / len(ys)
        spread_x, spread_y = sum((x - mean_x) ** 2 for x in xs), sum((y - mean_y) ** 2 for y in ys)
        together = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys))
        if spread_x > 0 and spread_y > 0 and together / math.sqrt(spread_x * spread_y) >= FIT:
            slope = together / spread_x
            why = "the slope of log2(SE) on log2(mean) over %d strains is %.2f" % (len(pairs), slope)
            if slope >= SLOPE_LOG: return "log2", why + ": the standard error increases in proportion to the mean, which suits a log scale"
            if slope >= SLOPE_ROOT: return "square root", why + ": the standard error increases with the square root of the mean, which is typical of counts"
            return "", why + ": the standard error does not increase with the mean, so keep the present scale"
        return "", "the standard errors do not increase with the means (skewness %.1f), so keep the present scale" % skew
    if min(values) > 0 and skew > SKEWED and abs(skewness([math.log2(value) for value in values])) < abs(skew):
        return "log2", "the values are skewed to the right (skewness %.1f), and a log2 scale makes their distribution more symmetric" % skew
    return "", "skewness %.1f; there is no reason to change the scale" % skew


def genomeThresholds(patterns, names, values, observed):
    """The highest LOD over every pattern when the values are dealt anew to the strains, PERMUTATIONS times. Returns the LODs that 5%, 10%
    and 63% of the deals reach, and the share of deals that reach the observed LOD. Sums over groups are read from tables by bit mask.
    (Rob Pike's fifth rule of programming: data dominates; choose the right data structures and the algorithms will almost always be
    self-evident. Here a group of strains is a row of bits, and the algorithm is three look-ups. One Rob's rule, put to work for another Rob.)"""
    n = len(names); place = {name: index for index, name in enumerate(names)}
    whole, partial = {}, {}                                                            # every strain on a side: mask of the first founder's -> count ; else (mask, mask)
    for pattern in patterns:
        first = sum(1 << place[name] for name in pattern["first"] if name in place)
        second = sum(1 << place[name] for name in pattern["second"] if name in place)
        n_f, n_s = bin(first).count("1"), bin(second).count("1")
        if n_f < MIN_GROUP or n_s < MIN_GROUP: continue
        if n_f + n_s == n: whole[first] = n_f
        else: partial[(first, second)] = (n_f, n_s)
    chunks = (n + 9) // 10
    split = lambda mask: [(mask >> (10 * chunk)) & 1023 for chunk in range(chunks)]
    whole_list = [(split(mask), n_f, n / (n_f * (n - n_f))) for mask, n_f in whole.items()]
    partial_list = [(split(first), split(second), n_f, n_s) for (first, second), (n_f, n_s) in partial.items()]
    mean = sum(values) / n
    total = sum((value - mean) ** 2 for value in values)
    if total <= 0 or not (whole_list or partial_list): return None
    deal, maxima = list(values), []
    chance = random.Random(SEED)
    deals = PERMUTATIONS if numpy is not None or (len(whole_list) + 3 * len(partial_list)) * chunks <= HEAVY else PERMUTATIONS_HEAVY
    if numpy is not None:                                                              # the same deals and the same formula, for every pattern at once
        rows = [(mask, (1 << n) - 1 - mask) for mask in whole] + list(partial)
        in_first = numpy.array([[(first >> at) & 1 for at in range(n)] for first, _second in rows], dtype=float)
        in_second = numpy.array([[(second >> at) & 1 for at in range(n)] for _first, second in rows], dtype=float)
        n_f, n_s = in_first.sum(axis=1)[:, None], in_second.sum(axis=1)[:, None]
        m = n_f + n_s
        dealt = []
        for _turn in range(deals): chance.shuffle(deal); dealt.append(list(deal))
        for block in range(0, deals, 100):
            y = numpy.array(dealt[block:block + 100]).T                                # strains by deals
            with numpy.errstate(all="ignore"):                                          # on some Macs the matrix product warns of overflow where there is none; and a pattern with no variance inside divides by zero, which the next line sets to 0
                s_f, s_s, q = in_first @ y, in_second @ y, (in_first + in_second) @ (y * y)
                all_mean = (s_f + s_s) / m
                inside = q - m * all_mean * all_mean
                r2 = numpy.where(inside > 0, numpy.minimum((n_f * (s_f / n_f - all_mean) ** 2 + n_s * (s_s / n_s - all_mean) ** 2) / inside, 1 - 1e-12), 0.0)
            maxima += [float(value) for value in (-m / 2 * numpy.log10(1 - r2)).max(axis=0)]
    for _turn in range(0 if numpy is not None else deals):
        chance.shuffle(deal)
        sums, squares = [], []
        for chunk in range(chunks):                                                    # for each 10 strains, the sum of any subset, by its bits
            part = deal[10 * chunk:10 * chunk + 10]
            table, table2 = [0.0] * (1 << len(part)), [0.0] * (1 << len(part))
            for mask in range(1, 1 << len(part)):
                low = mask & -mask; value = part[low.bit_length() - 1]
                table[mask] = table[mask ^ low] + value; table2[mask] = table2[mask ^ low] + value * value
            sums.append(table); squares.append(table2)
        best = 0.0                                                                     # the largest r2 among the patterns with every strain on a side: they share n, so the largest r2 is the largest LOD
        for bits, n_f, weight in whole_list:
            got = 0.0
            for chunk in range(chunks): got += sums[chunk][bits[chunk]]
            r2 = (got - n_f * mean) ** 2 * weight / total
            if r2 > best: best = r2
        top = -n / 2 * math.log10(1 - min(best, 1 - 1e-12))
        for bits_f, bits_s, n_f, n_s in partial_list:
            s_f = s_s = q = 0.0
            for chunk in range(chunks):
                s_f += sums[chunk][bits_f[chunk]]; s_s += sums[chunk][bits_s[chunk]]; q += squares[chunk][bits_f[chunk]] + squares[chunk][bits_s[chunk]]
            m = n_f + n_s; all_mean = (s_f + s_s) / m
            inside = q - m * all_mean * all_mean
            if inside <= 0: continue
            r2 = min((n_f * (s_f / n_f - all_mean) ** 2 + n_s * (s_s / n_s - all_mean) ** 2) / inside, 1 - 1e-12)
            lod = -m / 2 * math.log10(1 - r2)
            if lod > top: top = lod
        maxima.append(top)
    maxima.sort()
    reach = lambda share: maxima[min(len(maxima) - 1, int(math.ceil((1 - share) * (len(maxima) + 1))) - 1)]   # with + 1, a LOD at the threshold has a genome-wide P at or under the share (code review, 2 January 2027)
    return {"p05": reach(0.05), "p10": reach(0.10), "p63": reach(0.63), "genome_p": (1 + sum(1 for top in maxima if top >= observed)) / (1 + len(maxima)) if observed is not None else None,
            "permutations": deals, "seed": SEED, "patterns_tested": len(whole_list) + len(partial_list)}


def perfectFit(result, patterns, scan, at, score, thresholds, test, letters, value_of, say, flag):
    """The rest of the check when the fit at the locus is perfect: each haplotype has one value only, as for a Mendelian trait.
    The LOD of regression, -(n / 2) log10(1 - r2), has no upper limit when r2 is 1, and it changes with the number of strains alone. So this
    check gives no LOD. It gives the stretch over which the fit is perfect, any other place with a perfect fit, the chance of a perfect fit
    at one chosen place, and how often the permutations produced one anywhere in the genome. (Added 1 January 2027 for Cdm, the cadmium
    locus of Taylor 1973, the first trait studied in the BXD family: the check had printed a LOD of 156 and a false warning.)"""
    here, (first, second) = patterns[at], letters
    value = lambda group: "%g" % value_of[next(name for name in here[group] if name in value_of)]
    say("The fit at the locus is perfect: all %d strains with haplotype %s have the value %s, and all %d strains with haplotype %s have the value %s." % (score["n_first"], first, value("first"), score["n_second"], second, value("second")))
    say("For a perfect fit the LOD from regression has no upper limit, so no LOD is given. For comparison, the LOD of classical linkage with no recombinant among %d strains is %d x log10(2) = %.1f." % (score["n"], score["n"], score["n"] * math.log10(2)))
    runs = []                                                                          # stretches of neighboring patterns with a perfect fit
    for other, index in scan:
        if not other["perfect"]: continue
        pattern = patterns[index]
        if runs and runs[-1]["chromosome"] == pattern["chromosome"] and runs[-1]["last_index"] == index - 1: runs[-1].update(last_bp=pattern["last_bp"], last_index=index, patterns=runs[-1]["patterns"] + 1)
        else: runs.append({"chromosome": pattern["chromosome"], "first_bp": pattern["first_bp"], "last_bp": pattern["last_bp"], "first_index": index, "last_index": index, "patterns": 1})
    own = next(run for run in runs if run["first_index"] <= at <= run["last_index"])
    others = [run for run in runs if run is not own]
    say("The fit is perfect from %.2f to %.2f Mb on Chr %s (%d pattern%s). The crossovers of the strains with a value set these limits." % (own["first_bp"] / 1e6, own["last_bp"] / 1e6, own["chromosome"], own["patterns"], "" if own["patterns"] == 1 else "s"))
    if others: flag("The fit is also perfect at %d other place%s: %s. These strains cannot tell the places apart." % (len(others), "" if len(others) == 1 else "s", "; ".join("Chr %s %.2f to %.2f Mb" % (run["chromosome"], run["first_bp"] / 1e6, run["last_bp"] / 1e6) for run in others[:6])))
    else: say("No other place in the genome has a perfect fit.")
    ways = math.factorial(score["n"]) // (math.factorial(score["n_first"]) * math.factorial(score["n"] - score["n_first"]))   # math.comb needs Python 3.8; this runs on 3.7 too
    say("The chance of a perfect fit at one chosen place is 1 in %s (the number of ways to choose %d strains of %d)." % (format(ways, ","), score["n_first"], score["n"]))
    if thresholds and test != "cis":
        with_one = round(thresholds["genome_p"] * (1 + thresholds["permutations"])) - 1
        say("In %d permutations (the values were shuffled among the strains and tested at %d patterns), %d had a perfect fit at any place in the genome: genome-wide P %s." % (
            thresholds["permutations"], thresholds["patterns_tested"], with_one, "under %.3f" % (1 / (1 + thresholds["permutations"]) + 5e-4) if with_one == 0 else "%.3f" % thresholds["genome_p"]))
        if thresholds["genome_p"] > 0.05: flag("With so few strains a perfect fit can arise by chance somewhere in the genome (genome-wide P %.3f). Do not report it as a locus from this trait alone." % thresholds["genome_p"])
    result["perfect"] = {"chromosome": own["chromosome"], "first_bp": own["first_bp"], "last_bp": own["last_bp"], "other_places": len(others), "ways": ways}
    result["best"] = {"chromosome": own["chromosome"], "first_bp": own["first_bp"], "last_bp": own["last_bp"], "lod": None, "is_the_locus": True}
    result["grade"] = "look" if result["flags"] else "sound"
    return result


def withinGroups(names, values, first, second, groups):
    """The haplotype's effect after allowing for the groups of the family's strains (for the BXD family, the epochs). Model:
    value = mean of the strain's group + effect of the haplotype + error, with the strain as the unit. Both the values and the
    haplotypes are taken as differences from the mean of their group, and the LOD is that of what is left. A group with one
    strain is left out, since it has no spread. Returns None with fewer than two groups."""
    side = {name: 0.0 for name in first}; side.update({name: 1.0 for name in second})
    by = {}
    for name, value in zip(names, values):
        if name in side and groups.get(name) is not None: by.setdefault(groups[name], []).append((value, side[name]))
    kept = {group: members for group, members in by.items() if len(members) >= 2}
    n = sum(len(members) for members in kept.values())
    if len(kept) < 2 or n < 2 * MIN_GROUP + 1: return None
    sums = lambda pairs, mean_y, mean_x: (sum((y - mean_y) ** 2 for y, _x in pairs), sum((x - mean_x) ** 2 for _y, x in pairs), sum((y - mean_y) * (x - mean_x) for y, x in pairs))
    everyone = [pair for members in kept.values() for pair in members]
    whole = sums(everyone, sum(y for y, _x in everyone) / n, sum(x for _y, x in everyone) / n)
    inside, parts = [0.0, 0.0, 0.0], []
    for group, members in kept.items():
        part = sums(members, sum(y for y, _x in members) / len(members), sum(x for _y, x in members) / len(members))
        inside = [total + piece for total, piece in zip(inside, part)]
        low, high = [y for y, x in members if x == 0.0], [y for y, x in members if x == 1.0]
        parts.append({"name": group, "n_first": len(low), "n_second": len(high), "difference": sum(high) / len(high) - sum(low) / len(low) if low and high else None})
    if whole[0] <= 0 or whole[1] <= 0 or inside[0] <= 0: return None
    if inside[1] <= 0: return {"confounded": True, "n": n, "groups": parts}         # every group carries one haplotype only: haplotype and group cannot be told apart (code review, 2 January 2027)
    lod = lambda triple: -n / 2 * math.log10(1 - min(triple[2] ** 2 / (triple[0] * triple[1]), 1 - 1e-12))
    signs = {difference > 0 for difference in (part["difference"] for part in parts) if difference}
    return {"n": n, "r2": min(inside[2] ** 2 / (inside[0] * inside[1]), 1 - 1e-12), "lod": lod(inside), "lod_without": lod(whole), "groups": parts, "same_direction": len(signs) <= 1}


def check(patterns, trait, at, test="genome", letters=("B", "H"), groups=None):
    """The whole check of one trait at one pattern. patterns: every pattern of the genome, each {"pattern", "chromosome", "first_bp",
    "last_bp", "first": [strains with the first founder's haplotype], "second": [...]}. at: the index of the locus's pattern, or None
    for the trait's own best pattern. test: "cis" for a gene's own expression at the gene, else "genome". Returns numbers, sentences and flags."""
    names = sorted(name for name, value in trait["values"].items() if value is not None)
    values = [float(trait["values"][name]) for name in names]
    result = {"trait": trait["name"], "strains": len(names), "test": test, "flags": [], "sentences": []}
    say, flag = result["sentences"].append, result["flags"].append
    if len(names) < 2 * MIN_GROUP + 1:
        flag("Only %d strains have a value. This is too few to test." % len(names)); result["grade"] = "look"; return result
    value_of = dict(zip(names, values))
    scoreAt = lambda pattern, using: lodOf([using[name] for name in pattern["first"] if name in using], [using[name] for name in pattern["second"] if name in using])
    scan = [(scoreAt(pattern, value_of), index) for index, pattern in enumerate(patterns)]
    scan = [(score, index) for score, index in scan if score]
    if not scan: flag("No pattern has %d strains with a value on each side." % MIN_GROUP); result["grade"] = "look"; return result
    best_score, best_at = max(scan, key=lambda item: item[0]["lod"])
    if at is None: at = best_at
    here, score = patterns[at], scoreAt(patterns[at], value_of)
    result["pattern"] = {"pattern": here["pattern"], "chromosome": here["chromosome"], "first_bp": here["first_bp"], "last_bp": here["last_bp"]}
    if not score:
        flag("At this locus fewer than %d strains with a value carry one of the two haplotypes, so the locus cannot be tested with this trait." % MIN_GROUP); result["grade"] = "look"; return result
    result["score"], result["minus_log_p"] = score, minusLogP(score["r2"], score["n"])
    first, second = letters
    say("%d strains have a value. At the locus, %d strains have haplotype %s and %d have haplotype %s." % (len(names), score["n_first"], first, score["n_second"], second))

    # 4 (worked out first, because rules 3 and 5 need it). thresholds
    thresholds = genomeThresholds(patterns, names, values, score["lod"])
    result["thresholds"] = thresholds
    limit = None if test == "cis" or not thresholds else thresholds["p05"]             # the LOD the locus must reach in a scan of the genome
    passes = lambda other: minusLogP(other["r2"], other["n"]) >= CIS_LOGP if test == "cis" else (limit is None or other["lod"] >= limit)

    # 0. the groups of the strains, where the family names them (page 0.54). Rob Williams, 1 January 2027, of a stretch where the epochs of the BXD family
    # differ, and of a trait for which the test had been run by hand: "we have run the test and we should say: Test run and no issues for this trait."
    # So the test is run for every locus: does the haplotype's effect hold inside the groups? groups: (what the groups are called, {strain: its group}).
    if groups and groups[1]:
        inside = withinGroups(names, values, here["first"], here["second"], groups[1])
        if inside and inside.get("confounded"):
            result["groups_test"] = dict(inside, called=groups[0], passes=False)
            flag("In every group of the family (%s) the strains with a value carry one haplotype only at this locus, so an effect of the haplotype cannot be told from an effect of %s with this trait." % (groups[0], groups[0]))
        elif inside:
            holds = passes(dict(inside, n=inside["n"] - len(inside["groups"]) + 1))      # the model has one mean a group, so its test has n - groups - 1 degrees of freedom
            result["groups_test"] = dict(inside, called=groups[0], passes=holds)
            say("Inside the groups of the family (%s): allowing for the group of each strain, the LOD is %.1f (%.1f without), from %d strains in %d groups. %s" % (groups[0], inside["lod"], inside["lod_without"], inside["n"], len(inside["groups"]),
                "The difference between the haplotypes has the same direction in every group." if inside["same_direction"] else "The difference between the haplotypes does not have the same direction in every group."))
            if passes(score) and not holds:
                flag("Allowing for the %s of each strain, the LOD falls from %.1f to %.1f and the locus does not pass its test. The locus may be an effect of %s and not of the haplotype." % (groups[0], inside["lod_without"], inside["lod"], groups[0]))

    # 1. strains
    if len(names) < FEW_STRAINS: flag("Only %d strains have a value. With so few strains, only a large effect can be detected, and the size of the effect at the highest peak is overestimated." % len(names))
    if min(score["n_first"], score["n_second"]) < SMALL_GROUP:
        flag("Only %d strains have haplotype %s at the locus. One unusual strain can change the result." % (min(score["n_first"], score["n_second"]), first if score["n_first"] < score["n_second"] else second))

    # 2. outliers: over all strains, and inside each group at the locus
    over_all = [(name, z) for name, z in zip(names, robustZ(values)) if abs(z) > OUTLIER_Z]
    two_clusters = len(over_all) > max(2, len(names) // 10)
    median = lambda chosen: (sorted(chosen)[(len(chosen) - 1) // 2] + sorted(chosen)[len(chosen) // 2]) / 2
    groups = [[name for name in group if name in value_of] for group in (here["first"], here["second"])]
    medians = [median([value_of[name] for name in members]) for members in groups]
    apart, inside = abs(medians[0] - medians[1]), []
    nearer_other = sum(1 for which, members in enumerate(groups) for name in members if abs(value_of[name] - medians[1 - which]) < abs(value_of[name] - medians[which]))
    few_misfits = score["r2"] >= SPLIT and nearer_other <= MISFITS
    for which, members in enumerate(groups):
        others = [value_of[name] for name in groups[1 - which]]
        for name, z in zip(members, robustZ([value_of[name] for name in members])):
            value = value_of[name]
            far = len(members) >= 5 and abs(z) > OUTLIER_Z and abs(value - medians[which]) >= HALFWAY * apart
            nearer = abs(value - medians[1 - which]) < abs(value - medians[which])
            if far or (few_misfits and nearer):
                inside.append((name, z, "its value is within the range of the other group" if min(others) <= value <= max(others) else "its value is between the two groups and closer to the other group" if nearer else ""))
    result["outliers"] = {"over_all": [] if two_clusters else over_all, "two_clusters": two_clusters, "inside_its_group": inside}
    if two_clusters: say("The values form two separate groups (%d strains are far from the others). One strong locus produces this pattern. Outliers are therefore judged within each haplotype group at the locus." % len(over_all))
    elif over_all: flag("Possible outliers (more than %.1f robust standard deviations from the median): %s. Check the records of each strain before you keep or remove it, and report what you did." % (OUTLIER_Z, ", ".join("%s (%+.1f)" % item for item in over_all)))
    if inside: flag("Strains whose values do not match their haplotype group at the locus: %s. Possible reasons: the strain has its own variant, a crossover lies near the locus, or the animals were not the labeled strain." % ", ".join(
        "%s (%s)" % (name, where or "robust z %+.1f" % z) for name, z, where in inside))
    if score["perfect"]: return perfectFit(result, patterns, scan, at, score, thresholds, test, letters, value_of, say, flag)
    if not inside and (two_clusters or not over_all): say("No outliers were found%s (rule: robust z above %.1f and at least halfway to the other group, or closer to the other group than to its own)." % (" within the haplotype groups at the locus" if two_clusters else " among all strains or within the haplotype groups at the locus", OUTLIER_Z))

    # 3. scale
    on_scale, on_ranks, every_scale_passes = {}, None, True
    for name, changed in scales(values, trait.get("units")).items():
        other = scoreAt(here, dict(zip(names, changed)))
        if not other: continue
        on_scale[name] = other["lod"]
        if name == "ranks": on_ranks = other
        elif not passes(other): every_scale_passes = False
    result["lod_by_scale"] = on_scale
    advice, why = scaleAdvice(trait, names, values)
    result["scale_advice"] = {"use": advice, "why": why}
    say("LOD at the locus by scale: %s." % "; ".join("%s %.1f" % item for item in on_scale.items()))
    measured = [lod for name, lod in on_scale.items() if name != "ranks"]
    if max(measured) - min(measured) >= DEPENDS and (max(measured) - min(measured) >= QUARTER * score["lod"] or (passes(score) and not every_scale_passes)): flag("The LOD differs by %.1f between scales (%s), so the result depends on the choice of scale. Choose the scale for a stated reason before you look at the LOD, and report which scale you used." % (
        max(measured) - min(measured), "; ".join("%s %.1f" % item for item in on_scale.items() if item[0] != "ranks")))
    if on_ranks and passes(score) and not passes(on_ranks):
        flag("With ranks in place of the values, the LOD is %.1f and the locus does not pass its test. Ranks are not affected by extreme values, so the result depends on a few extreme values." % on_ranks["lod"])
    if advice: flag("Scale: %s. Consider the %s scale, and report the trait on that scale." % (why, advice))
    else: say("Scale: %s." % why)

    # 4. thresholds, in words
    if test == "cis":
        say("The expression of a gene, tested at the position of the same gene, is a single planned test: -log10 P is %.1f (LOD %.1f). The threshold is %.1f." % (result["minus_log_p"], score["lod"], CIS_LOGP))
        if result["minus_log_p"] < CIS_LOGP: flag("As a single test at the position of the gene, -log10 P is %.1f, below the threshold of %.1f. These data show no local effect." % (result["minus_log_p"], CIS_LOGP))
    if thresholds:
        standing = "significant (at or above the threshold for P = 0.05)" if score["lod"] >= thresholds["p05"] else "suggestive (between the thresholds for P = 0.63 and P = 0.05)" if score["lod"] >= thresholds["p63"] else "not suggestive"
        chance = "under %.3f" % (1 / (1 + thresholds["permutations"]) + 5e-4) if thresholds["genome_p"] <= 1 / (1 + thresholds["permutations"]) + 1e-12 else "%.3f" % thresholds["genome_p"]
        say("Genome-wide thresholds from %d permutations (the values were shuffled among the strains and tested at %d patterns): LOD %.1f for P = 0.05, %.1f for P = 0.10 and %.1f for P = 0.63. The locus has LOD %.1f (-log10 P of a single test: %.1f): %s; genome-wide P %s.%s" % (
            thresholds["permutations"], thresholds["patterns_tested"], thresholds["p05"], thresholds["p10"], thresholds["p63"], score["lod"], result["minus_log_p"], standing, chance,
            "" if thresholds["permutations"] == PERMUTATIONS else " (%d permutations were used instead of %d, because numpy is not installed for this Python and the family is large. The thresholds are less precise.)" % (thresholds["permutations"], PERMUTATIONS)))
        if test != "cis" and score["lod"] < thresholds["p05"]:
            flag("The LOD of %.1f is below the genome-wide threshold for P = 0.05 (%.1f): %s. Do not report it as a locus from this trait alone." % (score["lod"], thresholds["p05"], "suggestive" if score["lod"] >= thresholds["p63"] else "not suggestive"))

    # 5. one strain left out
    leave = []
    for name in names:
        rest = dict(value_of); del rest[name]
        other = scoreAt(here, rest)
        if other: leave.append((other["lod"], name, passes(other)))
    if leave:
        lowest, highest = min(leave), max(leave)
        result["one_left_out"] = {"lowest": lowest[0], "lowest_without": lowest[1], "highest": highest[0], "highest_without": highest[1]}
        say("When each strain is removed in turn, the LOD ranges from %.1f (without %s) to %.1f (without %s)." % (lowest[0], lowest[1], highest[0], highest[1]))
        fails = passes(score) and not lowest[2]
        if score["lod"] - lowest[0] >= DEPENDS or fails:
            flag("Without %s the LOD decreases from %.1f to %.1f%s. The locus depends strongly on this one strain." % (lowest[1], score["lod"], lowest[0], ", and the locus does not pass its test" if fails else ""))
        if highest[0] - score["lod"] >= DEPENDS: say("Without %s the LOD increases from %.1f to %.1f. This strain does not fit the locus." % (highest[1], score["lod"], highest[0]))

    # 6. the peak
    there = patterns[best_at]
    beside = there["chromosome"] == here["chromosome"] and min(abs(there["first_bp"] - here["last_bp"]), abs(here["first_bp"] - there["last_bp"])) <= NEAR
    result["best"] = {"chromosome": there["chromosome"], "first_bp": there["first_bp"], "last_bp": there["last_bp"], "lod": best_score["lod"], "is_the_locus": best_at == at or beside}
    if best_at == at: say("This locus has the highest LOD of this trait in the genome.")
    elif beside: say("The highest LOD of this trait in the genome (%.1f) is next to this locus, at %.2f to %.2f Mb." % (best_score["lod"], there["first_bp"] / 1e6, there["last_bp"] / 1e6))
    elif best_score["lod"] - score["lod"] >= ELSEWHERE:
        flag("The highest LOD of this trait is not at this locus. It is %.1f on Chr %s at %.2f to %.2f Mb. At this locus the LOD is %.1f." % (best_score["lod"], there["chromosome"], there["first_bp"] / 1e6, there["last_bp"] / 1e6, score["lod"]))
    else: say("The highest LOD of this trait is %.1f on Chr %s at %.2f to %.2f Mb, which is similar to the LOD at this locus (%.1f)." % (best_score["lod"], there["chromosome"], there["first_bp"] / 1e6, there["last_bp"] / 1e6, score["lod"]))
    result["grade"] = "look" if result["flags"] else "sound"
    return result


CANNOT_SEE = ("This check cannot detect: how many traits were examined before this one was chosen; effects of batch, sex, age and litter; animals that were not "
              "the labeled strain; and relatedness among strains. Map the trait with a mixed model (GEMMA in GeneNetwork) before you report a locus.")


def reportText(title, result):
    """The check of one locus as plain lines, for the file that serve.py writes."""
    lines = [title, "  Result: %s" % ("no warnings" if result.get("grade") == "sound" else "%d warning%s" % (len(result["flags"]), "" if len(result["flags"]) == 1 else "s"))]
    lines += ["  WARNING: " + text for text in result["flags"]] + ["  " + text for text in result["sentences"]]
    return lines
