# Algorithm

EHH-based statistics follow, for every core site, how the haplotypes that
share its allele break apart as the window grows away from it. hapbin,
rehh and selscan's classic engine compute each core's curve on its own,
extending outwards from that core, so neighbouring cores repeat much of the
same work. selscan's classic engine (since v2.1, Rahman et al. 2025)
updates a core's haplotype groups incrementally at each step instead of
rebuilding them, but it still works core by core, with each core a separate
task that walks its own sites.

houki instead makes one pass over the sites in each direction with the
positional Burrows–Wheeler transform (PBWT, Durbin 2014). At every site,
the PBWT's sort order shows which haplotypes still match back to each
core, for all active cores at once. houki updates every core's pair counts
from the haplotype groups that split at that site. The result is the same
EHH, computed exactly, at a cost that in practice grows linearly with the
number of loci and of haplotypes.

gensel (Han and Manica 2026) and selscan's default engine from v3.2.0 use
the PBWT too, in another way: at each core they read the whole curve of one
direction from the match lengths between neighbours in the sorted order.

The first part of this page explains the idea. The second follows the code
from the input to the output, one part at a time, with a link to where
each part is defined.

## The idea

### What EHH needs is pair counts

Take a core site *c* and one of its alleles. EHH at a site *k* further
along is the share of pairs of haplotypes carrying that allele that are
identical over the whole stretch from *c* to *k*. Group the haplotypes
that are identical over that stretch, and call each group a **family**. A
family of *n* haplotypes holds C(*n*, 2) = *n*(*n*−1)/2 identical pairs, so

> EHH(*c*, *k*) = Σ C(*n*, 2) over the families of the allele ÷ the
> number of pairs at the core.

iHH is the area under this curve, and iHS, nSL, XP-EHH and the others are
built from such areas. Everything therefore follows from one quantity, the
number of identical pairs per allele for every core and every step away
from it.

### The PBWT gives every core's families at once

The PBWT keeps the haplotypes sorted at each site *k*, by their allele at
*k*, then at *k*−1, and so on backwards. In this order, haplotypes that
agree over a long stretch ending at *k* sit next to each other. Two arrays
describe the order at site *k*. `a_k` lists the haplotypes in sorted
order. `d_k` is the divergence array, where `d_k[i]` is the first site
from which the haplotype at position *i* and the one before it agree up to
*k*. Everything rests on one fact.

> `a_k[i]` and `a_k[i-1]` agree on every site from *c* to *k* if and only
> if `d_k[i] <= c`.

So the haplotypes that agree from *c* to *k*, the families of core *c*,
are runs of neighbours in the sorted order, and the runs end wherever
`d_k[i] > c`. One sorted order serves every core. A core further back only
uses a different threshold on the same array.

### What this buys

Two properties of the order make this fast.

1. **Each step changes little.** When the stretch grows by one site, a
   family can only split, and into at most two parts, the haplotypes with
   allele 0 at the new site and those with allele 1. A family of *n* that
   splits into *z* and *o* loses *z* × *o* identical pairs. A core's pair
   count therefore does not have to be recounted at each step. It is
   updated by what the splits lose, and only families that split need any
   work. A core starts with two families and can never have more than *M*,
   the number of haplotypes, so it sees at most *M* − 2 splits over its
   whole curve.
2. **Each family has one core allele.** Every family includes the core
   site, so all its haplotypes carry the same allele there. Counting pairs
   separately for the derived and the ancestral allele costs one lookup
   per family instead of one per haplotype.

The pair counts are integers, so this gives exactly the EHH that a
per-core computation gives. It is not an approximation.

## From the idea to the code

A run passes through these parts in order.

1. **Load** the VCF into a panel of alleles.
2. **Plan** chunks of each chromosome for the threads.
3. **Scan** each chunk in both directions. At each site, update the PBWT,
   update the pair counts of the active cores, and add to each core's
   integral where its EHH changed.
4. **Write** the results in order, then normalise them and summarise
   windows.

The pair counts per core and allele are the interface between the scan and
the statistics. Everything below them (the panel, the PBWT and the pair
counts) is shared. Each statistic only adds the rules that turn pair
counts into its integral.

### The panel

[`Panel`](../src/panel.rs#L12) holds one chromosome after loading. For each
site, it stores one bit per haplotype (allele 0 or 1), packed into 64-bit
words, with all sites in one block of memory, site after site. The scan
reads one site at a time, so this layout keeps each read in one place.
Each site also keeps its position in base pairs and a coordinate in Mb
(position ÷ 10⁶). The output prints the position, and `--max-extend` and
the overlap between chunks compare it in whole bp. Integration steps and
gap scaling use the coordinate. Sites below the MAF threshold are removed
while loading.

### The PBWT step

[`Pbwt::update`](../src/pbwt.rs#L496) moves the sorted order and the
divergence array from one site to the next, in one pass over the
haplotypes (Durbin 2014, Algorithm 2). [`Pbwt`](../src/pbwt.rs#L462) holds
both arrays. What it sorts is an [`Alphabet`](../src/pbwt.rs#L14), which
is haplotypes by allele, haplotypes by allele with two populations (XP),
or individuals by genotype (unphased, see below). The same pass also
records the prefix counts that the pair-count engines read.

On x86-64 processors with AVX2, [`pass`](../src/pass.rs) does this for
eight haplotypes at a time. It reads their alleles from the packed row by
one gather and keeps them as bits. The positions where the allele changes
are an XOR of those bits, and a table gives the prefix counts. Order and
divergence move in blocks. Within a run of one allele the divergences stay
as they are, so only the first of each run is computed: it is the largest
since the allele's last haplotype. The result is the same as that of the
plain step, which other processors use.

### Counting pairs as families split

The pair-count engines implement [`LazyEngine`](../src/engine.rs#L20). At
each site, they update the pair counts of every active core and report
which cores changed. One engine,
[`Engine`](../src/incremental/mod.rs#L174), does this for every statistic,
and a [`Rule`](../src/incremental/mod.rs#L93) says what a core keeps and
what a split takes away. On wide panels every statistic on phased
haplotypes uses a second engine, which works on groups of haplotypes and
is described below. The rule for
iHS and nSL,
[`Alleles`](../src/incremental/alleles.rs#L59), keeps each core's pair
count per allele and subtracts what each split loses. At each site, before
the PBWT update, it works on the previous order (`a`, `d`).

1. **Find where the new allele changes.** These are the positions *i*
   where the haplotypes `a[i-1]` and `a[i]` differ at the new site. A
   family splits exactly when it contains such a position. The same pass
   counts the ones of the new allele along the order, so the zeros and ones
   in any run can be read off directly.
2. **Assign each split to one range of cores.** A change at *i* lies inside
   a family of every core from `d[i]` on. Two neighbouring changes fall
   into the same family once the threshold passes the largest `d` between
   them, so each change is made responsible for the cores from `d[i]` up
   to that point. This way every split is counted exactly once.
3. **Apply the splits.** For a change and a core *c* it is responsible
   for, the family's ends are the nearest positions with `d > c` on either
   side, and they move outwards as *c* grows. Between two values of *c* at
   which an end moves, the family is the same for a whole run of cores, so
   its ends and the zeros × ones pairs it loses are found once per run.
   Each core of the run whose curve is still being integrated loses them,
   in the class of the family's core allele. A core that is finished takes
   no more splits.
4. **Update the PBWT.** The new site becomes a core, starting with two
   families, the haplotypes with allele 0 and those with allele 1.

[`for_each_segment`](../src/incremental/walk.rs#L30) finds the splits and
their runs of cores, in the same way for every rule.

### Groups of haplotypes

On a wide panel, most neighbours in the sorted order carry the same
alleles over the whole stretch that any active core still looks at. Take
the oldest core whose curve is still being integrated. Neighbours whose
`d` is no later than that core agree at every site since it, so no active
core has a family that ends between them. From 2,000 haplotypes on, iHS,
nSL, iHH12, XP-EHH, XP-nSL and Rsb keep one entry for each such group, with
its size, and for each haplotype only the number of its group
([`Grouped`](../src/incremental/grouped.rs#L356)).

At a site, the scan counts the carriers of the rarer allele in each group
and cuts the groups that hold both alleles in two. It then updates the
order and the pair counts over the groups in the way described above, with
sizes in place of positions. What a split takes follows from the sizes, so
the pair counts are the same and the output is unchanged. With two
populations, a group also has the number of its haplotypes in the first
one, and that population's carriers are counted apart. iHH12 finds a
core's largest families again from the sizes. As old cores finish,
neighbouring groups that no core can tell apart any more are merged.

A site then costs the count of its rarer allele plus the number of groups,
not the number of haplotypes. How many groups there are depends on the
data. Once they are too many, the labels cost more than they save, and the
scan goes on without them, from the same order, to the end of its task.
For iHS and nSL that is more than a sixth of the haplotypes. Their groups
also hold the alleles at every active core, in up to 16 MB a task. The
other statistics need no such alleles and go on with groups up to a third.

### Integrating only where EHH changes

A core's EHH changes only at its first step and at the sites where its
pair counts change, so a curve's integral is a sum over those sites. By
parts, twice that integral times the pairs the EHH is over is

```text
2 P[end] X[end] - 2 P[core] X[core] + sum over the splits of lost (X[k-1] + X[k])
```

with P the pairs that agree, X the position along the scan and `lost` what
a split takes. A split's term is the same for every core whose family it
is, so the engine adds it where it subtracts the pairs
([`Areas`](../src/incremental/kept.rs#L23)), and nothing is done at the
sites between. X counts 2^-52 of a base pair, or of a site where a step is
one, so every term is a whole number. The sums are exact. They do not
depend on the order the splits arrive in or on where a chunk begins, and
one division at the end of a curve gives the integral as the nearest
`f64` ([`ratio`](../src/integrate/sums.rs#L66)). They are taken modulo
2^128, which the largest panel's integral still fits
([`fits`](../src/integrate/sums.rs#L45)).

The integrators are then called only where a curve ends. A core says how
many pairs a class may keep before it must be looked at again, and a class
whose curve has ended takes no more splits. A curve also ends at the step
where it reaches `--max-extend`, which cores do in position order, so one
pointer finds them, and at the end of the range.

Along a genetic map (`--map`) the steps are no multiples of any unit.
There the integral is summed in floating point, a stretch of constant EHH
at a time: the scan keeps one running sum of step lengths per direction,
in double-double precision, and a core adds EHH × the length since its
last change where its pair counts change. iHH12 is summed the same way,
since its EHH12 follows the two largest families and not the pairs alone.

The rules of each statistic live in an integrator. The scan uses
[`LazyIntegrator`](../src/integrate/mod.rs#L540). The trace build and the
tests use [`Integrator`](../src/integrate/mod.rs#L327), which visits every
core at every step. [`Steps`](../src/integrate/steps.rs#L11) holds the
shared step lengths, and [`halves`](../src/scan/drive.rs#L77) runs one
direction of a chunk. Each allele's curve stops at the EHH cutoff, the
core stops when both have, and gap scaling, `--max-extend` and truncation
at chromosome ends apply as in a step-by-step integration.

[`Ihs`](../src/integrate/ihs.rs#L157) holds the iHS rules. The distance of
a step comes from a [`Distance`](../src/integrate/ihs.rs#L47), which is
[`Physical`](../src/integrate/ihs.rs#L78) in Mb, or
[`Genetic`](../src/integrate/ihs.rs#L107) from `--map`. How far a curve may
reach is always physical. [`Nsl`](../src/integrate/nsl.rs#L73) counts
steps in sites. Every statistic shares one
[`Gaps`](../src/integrate/mod.rs#L31). `--gap-scale` shortens a step
across a long gap, with a formula that depends on what the step measures,
and a curve that crosses a gap over `--max-gap` is not reported. A
[`Homozygosity`](../src/integrate/mod.rs#L152) type forms EHH from the
engines' pair counts, `Binomial` by default and `Squared` with `--alt`.
Each integrator is compiled once for each type, so the default scan never
tests the option. `--wagh` changes only XP's per-population normaliser,
which is set once per core.

An integral that lies exactly halfway between two six-decimal values is
printed as the `f64` nearest to it prints, whatever the threads, the teams
or the statistics that share the pass. Such ties are common, because
positions are whole base pairs and EHH is a simple ratio: about one
printed integral in a thousand, and more for unphased iHS. The trace build
integrates step by step, so it can print such a tie as the other of the
two values.

### Several statistics in one pass

iHS and nSL count the same pairs, by the core's allele, so
`houki --ihs --nsl` scans once ([`IhsNsl`](../src/integrate/ihs.rs#L495)).
One PBWT and one engine per direction ([`drive`](../src/scan/drive.rs#L1))
hand each core's changed counts to both integrators
([`Members`](../src/scan/drive.rs#L21), a pair of
[`Lazy`](../src/scan/drive.rs#L56)), each with its own step lengths and
stops. A core leaves the engine when both are done with it. The chunk
overlap covers both reaches ([`Reach`](../src/integrate/mod.rs#L396)`::Both`,
the reach in bp and in sites). The output is byte-identical to separate
passes (`--separate-passes`). XP-EHH, XP-nSL and Rsb count the same pairs
too, within each population, and share a pass the same way, any two or all
three ([`XpJoint`](../src/integrate/xpehh.rs#L145),
[`XpRsb`](../src/integrate/rsb.rs#L124),
[`XpJointRsb`](../src/integrate/rsb.rs#L159)).

The shared pass saves the second PBWT pass and the engine work on cores
that both statistics still need. It costs memory, because the totals of
both statistics are kept for normalisation (16 bytes per site each) and
each thread holds both integrators. On the chicken panel (11.28 million
sites), that is 172 MiB plus about 3–7 MiB per thread.

### Statistics with other needs

- **XP-EHH and XP-nSL** count pairs within each of two populations and
  pooled. The rule is [`Pops`](../src/incremental/pops.rs#L73), and the
  statistic's rules are in [`XpEhh`](../src/integrate/xpehh.rs#L289). The
  populations are counted along the new order, where the haplotypes of
  each allele lie together. One running count of the first population then
  gives its zeros and its ones in any family.
- **iHH12** needs, at each step of each core, its identical pairs over all
  haplotypes and the sizes of its two largest families
  ([`Ihh12`](../src/integrate/ihh12.rs#L85)). Its rule,
  [`LargestFamilies`](../src/incremental/top.rs#L15), counts pairs over
  all haplotypes, and each split also updates the core's
  [`Top`](../src/incremental/top.rs#L203). `Top` holds the sizes of eight
  families, the largest ones, and a bound that no other family exceeds.
  Families only shrink, so a split of a family below the bound cannot
  change the two largest and costs one comparison. When the second largest
  falls below the bound, the core is recounted from the sorted order at
  its next change, in one pass. This is exact and takes 36 bytes per core.
- **Unphased iHS and nSL** run the PBWT over individuals, whose genotype
  (0, 1 or 2 copies) is the sum of their two haplotypes. The alphabet
  [`Individuals`](../src/pbwt.rs#L138) has three symbols, and the rule
  [`Genotypes`](../src/incremental/geno.rs#L20) splits a family into up to
  three parts. The statistic's rules are in
  [`Unphased`](../src/integrate/unphased.rs#L171).
- **H12** and its relatives (H1, H123, H2/H1) need the distinct haplotypes
  of a window and their counts. The windows' starts and ends cut the
  sites into blocks. Over a block, two haplotypes get the same label
  exactly when they agree there, and the labels of two neighbouring runs
  of blocks, taken as pairs, give the labels of both together. The scan
  keeps the labels of the runs that end at a fixed site and start at each
  window's start, and extends one run after that site, so a window costs
  about three joins whatever its size. Where the blocks are shorter than
  about 30 sites, H12 runs the PBWT in place of this. After its update at
  a window's last site *e*, the haplotypes that agree over the whole
  window from *s* are the runs not broken by a `d[i] > s`. One pass over
  the order gives them,
  without pair counts ([`GarudWindow`](../src/garud.rs#L43)). The values
  are sums of integer counts, so they do not depend on the order of
  summation. Windows are scanned in chunks of consecutive windows, each
  from a fresh PBWT, so the output is the same at any thread count.

### Running in parallel

Chromosomes are independent. Each is split into chunks, and each chunk
into two tasks, one per direction, because a core's rightward and leftward
curves share nothing until its locus is joined. The tasks of all
chromosomes share one queue in output order
([`scan_panels`](../src/schedule.rs#L872)), so a thread moves on to another
chromosome instead of waiting behind a short one. Of a chunk's two
directions, the longer is taken first.

Work per site varies along a chromosome, since more cores stay active near
a sweep. Chunks therefore shrink as the remaining work shrinks. Each takes
1/*T* of the sites still to plan over all chromosomes, for *T* threads.
Large chunks come first and small ones fill the end, and since each chunk
re-reads its overlap, a few large chunks cost least. No chunk is larger
than an equal share of all sites, or smaller than half its overlap, unless
the input is too short to give every thread a task at that size
([`plan_panels`](../src/schedule.rs#L160)).

A chunk must also read the sites its cores' curves can reach beyond its
edges. A finite `--max-extend` bounds that reach, so the overlap is
bounded too. Each statistic states its reach
([`Statistic`](../src/scan/mod.rs#L1)), in bp for iHS and in sites for
nSL, and [`extend_bounds`](../src/schedule.rs#L28) turns it into the sites
to read. Each direction needs only its own side. A core's families depend
only on the sites from the core on, so the rightward scan of a chunk can
start at its first core. Overlap sites update the PBWT but start no cores,
and a scan stops once all its cores have finished, so the overlap usually
costs far less than its length suggests. `--max-extend 0` removes the
bound and runs on one thread.

A task works on about 20 bytes per haplotype, for the PBWT's columns and
the prefix counts. No more tasks run at once than the last-level cache
holds ([`Schedule`](../src/schedule.rs#L351)). Beyond that, they compete
for memory bandwidth, and more threads would be slower. A task that scans
groups of haplotypes reads the labels of a site's carriers, not whole
columns. From 10,000 haplotypes on it is counted as 2 bytes per haplotype,
so many more of them run at once, and a narrower panel is planned as if it
had no groups. Each runs on one thread, and on a short input its chunks
are at least a quarter of the overlap.

When the cache, or a short input, leaves at least a team's worth or half
of the threads idle, and there are at least 100,000 haplotypes, a team of
threads shares one task instead
([`choose_teams`](../src/schedule.rs#L692)). On 8 threads and a 36 MB
cache, which holds one task of 1,000,000 haplotypes, that is one team of
8. iHS, alone or with nSL, takes teams only from 400,000 haplotypes on,
where a scan by groups would have at most half as many tasks as threads and
leave at least 11 threads without one
([`few_tasks`](../src/schedule.rs#L412)). On 1 Mb that is so at 22 threads,
but not at 16, which have 8 tasks. It is mostly a short input that has so
few. A task reads up to an overlap past its chunk, so on 1 Mb smaller
chunks do not end the scan sooner. A small cache makes it longer inputs as
well, since the chunks are planned for the tasks it holds at once: with 32
MB and 44 threads, 5 Mb of 1,000,000 haplotypes. nSL alone, iHH12, XP-EHH,
XP-nSL and Rsb on phased haplotypes take teams only under `--team`, since
they scan groups faster than a team scans columns.

The team splits the PBWT order into blocks, one per thread
([`team.rs`](../src/team.rs)), and at each site every thread does three
things.

1. It reads its block's new alleles, counts them, finds where they change,
   and summarises the divergence its block carries past its end.
2. From the counts and carries of the blocks before it, it writes its
   entries into the new order and its part of the prefix counts. This is
   Durbin's update as a stable radix pass.
3. It applies the splits of the change positions in its block to the
   cores' pair counts, gathered per core and added once.

The leader then integrates the cores whose counts changed, as on one
thread. A team takes 11 threads. Where there are fewer than 11, unphased
statistics and H12 make one team of them all, and the statistics scanned by
groups of haplotypes (iHS, nSL, iHH12 and the phased XP statistics) make none
unless `--team` asks for it. Where there are too few tasks for a team each, the
threads are shared out evenly between fewer teams, which are then larger:
two tasks on 44 threads make two teams of 22.
iHH12's largest families are not a sum, so a split updates them under
the core's lock, and a core whose two largest families became unknown is
recounted by the whole team, each thread over its block. H12 runs on
teams the same way where its windows start closer than about 30 sites,
with its groups counted at each window's last site. A scan uses at most
one thread per physical core, and so does reading the VCF.

The output is byte-identical at any thread count. Pair counts are
integers, so the order in which threads find them does not matter, and the
output is written in order. Each thread formats its chunk's rows in pieces
of 4,096 sites ([`PIECE`](../src/output.rs#L86)), and one writer thread
([`Ordered`](../src/output.rs#L379)) writes the pieces of every output in
order as they become available. Pieces waiting for an earlier one are
capped at 64 MiB + 4 MiB per thread. Above the cap, a thread waits before
taking its next chunk. A run keeps no per-site results except what
normalisation and windows need, which is two totals per site, 16 bytes
([`Ihh`](../src/scan/mod.rs#L155)).

Reading is parallel too. A bgzip-compressed VCF is cut into batches of
whole BGZF blocks and a plain one into byte ranges, and each thread takes a
batch and parses its rows ([`parse`](../src/input/pipeline.rs#L29)). A
bgzip batch is inflated one block at a time into a small window, and the
rows are parsed from it as they come: a row whose genotypes are all `0|0`,
`0|1`, `1|0` or `1|1` goes straight into its bits, so its text is never
held whole, and any other row is gathered and read as text. A row split
between two batches is parsed as soon as both pieces are there. Gzip that
is not bgzip, and standard input, are read on one thread and parsed on all,
in the same way.

In a wide table most of a block's compressed data says "copy the fields
from there", so a block whose rows are all of this kind is not turned into
text at all: a copied field becomes two copied bits
([`BitTable`](../src/inflate/table.rs#L88)). The block's checksum is
worked out from the bits. A block that holds anything else is read again
as text. This is done where a row's genotypes are longer than its other
fields and 2,048 bytes together, since a narrower table is read faster as
text. One thread reads a bgzip file in the same way, one block after
another.

The filters that need neighbouring rows (duplicate positions, sort order,
chromosome runs and MAF) then run in file order. When a row's neighbours in
the same batch show that it is neither a duplicate nor out of order, the
thread that parsed it also filters it. The rows at a batch's edges and
around a rejected row go through the ordered filters one by one, and so
does every row when a region is selected.

With `--pops`, the same parse fills one set of panels for each population
([`read_vcf_many`](../src/input/vcf.rs#L147)). A row's line, position,
polarity and genotypes are read once, and each population's bits are
copied out of the row's. Every population has its own ordered filters,
which see the rows a parse of that population alone would show them. The
chunks of every population then go into one queue, so that many small
populations use all threads. Every panel stays in memory until the last
population is scanned.

### Cost

Per site, the scan costs one pass over the haplotypes for the PBWT and the
change positions, or over the rarer allele's carriers and the groups where
it scans by groups, then one update per split and one integrator step per
core whose pairs changed. On the 100-haplotype benchmark panel `dense`, the
family walk (below) makes 3.42 × 10⁹ family visits and 1.94 × 10⁸
integrator steps. The incremental scan makes 1.91 × 10⁷ split updates and
1.67 × 10⁷ steps.

## The family walk

[`FamilyWalk`](../src/engine.rs#L86) lists every family of every active
core at every site instead of updating counts. It is kept for the work
trace and for statistics that need the family lists themselves, and it
implements [`PairEngine`](../src/engine.rs#L59). At each site, it does
five things.

1. **Update the PBWT.**
2. **Retire** finished cores by advancing a low-water mark.
3. **Bucket** the positions by their `d`, keeping those above the
   low-water mark.
4. **Find each family's parent**, the family it was split from, in one
   pass with a stack. The family split at position *i* runs from the
   nearest *j* < *i* with `d[j] > d[i]` to the nearest *j* > *i* with
   `d[j] >= d[i]`.
5. **Lower the threshold** one core at a time, splitting families as it
   goes, and count each active core's pairs per allele.

It walks the threshold downwards because lowering it only splits families,
and a split replaces one entry of the family list by at most two. Families
of one haplotype hold no pairs, so they are kept off the list. The pair
sums visit only families of two or more, whose number grows more slowly
than *M*.

## Code layout

The modules, in the order data flows through them:

- `input/vcf.rs` reads plain, gzip or bgzip VCF, the header and the rows
  of a block.
- `input/pipeline.rs` parses rows on several threads and merges them in
  file order, for every kind of input.
- `input/blocks.rs` parses the rows of a bgzip batch block by block, as
  they are inflated.
- `inflate.rs` is the decoder of BGZF blocks, to text, and
  `inflate/table.rs` the same for blocks of a wide table, to bits.
- `input/filter.rs` drops duplicate positions, checks sort order and
  chromosome runs, and applies the MAF filter and the region.
- `input/index.rs` reads a `.tbi` or `.csi` index, so that `--chrom` and
  `--region` start at the region's first row.
- `input/ancestral.rs` polarises sites by `INFO/AA` (`--ancestral`).
- `input/report.rs` counts what the input filters dropped, per chromosome.
- `input/region.rs` handles `--chrom` and `--region`, meaning which
  chromosomes are read and which of their sites are scored.
- `input/map.rs` reads a genetic map (`--map`) and places each site on it.
- `panel.rs` has `Panel`, one chromosome's alleles, positions and
  coordinates.
- `pbwt.rs` has the PBWT update over an `Alphabet` (alleles, alleles with
  two populations, or genotypes), for one thread and for a team's blocks.
- `pass.rs` has the same update for eight haplotypes at a time, on
  processors with AVX2.
- `engine.rs` has the `LazyEngine` and `PairEngine` traits and
  `FamilyWalk`.
- `incremental/` has the pair-count engine `Engine` and its rules, one
  file each: `Alleles` (iHS, nSL), `Pops` (XP), `LargestFamilies` (iHH12),
  `Genotypes` (unphased iHS, nSL) and `GenotypePops` (unphased XP). It
  also has `Grouped`, the engine of the phased statistics over groups of
  haplotypes,
  the split walk, and the bit sets of the cores still integrated and of
  those a step changed.
- `families.rs` has the family walk's descent, used by the trace build.
- `integrate/` has the `Integrator` and `LazyIntegrator` traits, the
  shared step lengths, and one file per statistic with its rules and its
  `Statistic` impl, which says how it is scanned.
- `scan/` has the `Statistic` trait that the scheduler uses and the code
  that joins both directions into a locus (`mod.rs`), the lazy scan of one
  direction (`drive.rs`), and the eager scan of the trace build and the
  tests (`eager.rs`).
- `cores.rs` counts the physical cores a run may use, the default for
  `--threads` and the most that the scan and the load start.
- `schedule.rs` plans the chunks, decides how many tasks run at once,
  whether they scan by groups and on which teams, and holds the shared
  queue.
- `team.rs` runs one direction's scan, or H12's columns, on a team of
  threads that split the haplotypes.
- `garud.rs` computes H1, H12, H123 and H2/H1 in windows of sites.
- `output.rs` has the output names, the row formatting and the ordered
  writer.
- `post/` has the normalisation, `houki norm` over files, and the windows.
- `run.rs` runs a run's stages in order.
- `textio.rs` opens input in batches for the parsing threads, and writes
  plain or BGZF output.
- `runlog.rs` writes the run report on stderr and in `<PREFIX>.log`.
- `settings.rs` holds the settings record, `<PREFIX>.settings.json`: its
  one writer and reader, and the log's parameter lines printed from it.
- `counters.rs` and `trace.rs` hold the work counters and the work trace,
  compiled in only with `--features counters` and `--features trace`.

## References

Durbin R (2014). Efficient haplotype matching and storage using the
positional Burrows–Wheeler transform (PBWT). *Bioinformatics*
30:1266–1272. doi:10.1093/bioinformatics/btu014

Han J-X, Manica A (2026). tidygensel and gensel: exact EHH-based selection
scans with the positional Burrows-Wheeler transform. *bioRxiv*.
doi:10.64898/2026.12.15.774234

Rahman A, Smith TQ, Szpiech ZA (2025). Fast and memory-efficient dynamic
programming approach for large-scale EHH-based selection scans.
*Molecular Biology and Evolution* 42:msaf275. doi:10.1093/molbev/msaf275
