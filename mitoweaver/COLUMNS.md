# MitoWeaver output columns

Every table is tab-separated with one header line and no comment lines. `.` means "not applicable" or "not
measured". Simple lists are comma-separated; nested diagnostic values are JSON. Read support is deduplicated by
original read ID within each observed cell, including across split path pieces. A read can support several cells;
their summed votes are not a count of distinct reads.

## Names used everywhere

| Notation | Meaning |
|---|---|
| `m12` | a node of the mt graph (`mt_graph.gfa`) |
| `m12+` / `m12-` | node m12 read forward / reverse complement |
| `m12H` / `m12T` | the head / tail end of node m12 (a read enters `m12+` at H and leaves at T) |
| `m39H>m23T` | a port: the link from node end m39H (outside a unit) into node end m23T (inside it) |
| `m45+,m15+,m40-` | a walk: oriented nodes in order |
| `R*` | repeat region: a repeat whose copies reads span, with its entry and exit ports |
| `Z*` | zero-length junction: a repeat too short to be a node (it sits in the link overlaps) whose copies recombine in >= 2 % of the reads at every end; a port is a node end. A short repeat that almost never recombines has no junction in the graph: its rare recombinant links are J units |
| `L*` | long stem, one row per forking end: a Y or repeat chain fewer than 10 reads span (usually longer than the reads); the shares at the fork are measured, the pairing across the stem is not |
| `T*` | tip: a chain with a free end; no circle can pass it |
| `N*` | rare node: a node with no structural link; carried only by rare links |
| `V*` | variant: a minor sequence path beside a major path between matching node ends; this graph relationship does not establish heteroplasmy, sequence origin or whole-molecule phase |
| `J*` | rare link: >= 3 reads but < 2 % of the reads at one of its ends; it exists and does not shape the structural backbone, but circuits may use it as a minor transition |
| `C*` | circuit: a closed walk through the mt graph whose every transition is seen in >= 3 mt reads (a candidate sub-conformation: each step is measured, the whole molecule is not; see phased / untestable / long_stems) |
| `G*` | copy group of the projection: nodes that must carry the same copy number |
| structural link | >= 3 mt reads and >= 2 % of the reads at both of its node ends |
| layer | number of minor transitions a circuit uses (a transition with < 20 % of the reads at the less-used of its two ends) |

## junctions.tsv — one row per unit

| Column | Meaning |
|---|---|
| unit | R / Z / L / T / N / V / J id |
| kind | repeat_region, zero_length, long_stem, tip, rare_node, variant, rare_link |
| bp | length of the unit's nodes (0 for Z and J) |
| nodes | member nodes (R) or the unit's walk |
| ports | R: `outside>member` ports; Z: node ends; L: `branch>fork` ports; T/N: ends it is linked to; V: the two flanking ends; J: its two ends |
| spanning_reads | R: mt reads passing from one port to another; Z: reads crossing; L: reads spanning the stem (< 10); V: reads on the allele; J: reads on the link |
| partial_reads | R: mt reads entering and ending inside (their exit is unknown) |
| status | resolved (pairings measured), pairing_not_measured (L), off_circle (T, N), minor_allele (V), below_structural_share (J) |
| detail | `key=value;...`: R rare_reads (reads on pairings outside the major components); L stem_kind (Y or repeat), fork, stem, stem_into, fork_depth / stem_depth (depth next to the fork / stem end, relative to the single-copy median); V major (the major allele's walk); J share_a / share_b (its share of the reads at each end) |

## pairings.tsv — one row per unit and pairing

| Column | Meaning |
|---|---|
| unit | R / Z / L id |
| port_a, port_b | the two ports a read used (unordered); for L, port_a is the branch taken at the fork and port_b is `.` (the far side is not measured) |
| mt_reads | mt reads that made this pairing |
| all_reads | all candidate reads that made it (mt and nuclear) |
| mt_share | mt_reads / all mt reads of the unit |
| numt_typed_reads | of mt_reads, those carrying one NUMT allele and no mt allele (reads.tsv site_call numt_weak; numt_strong reads are source nuclear_numt since 0.9.19 and not in mt_reads); for L, of the mt reads passing that fork link |
| mt_reads_excl_numt_typed, mt_share_excl_numt_typed | the pairing without those reads, share over the unit's mt reads without them (numerator and denominator both reduced): a scenario in which every such read is nuclear. It is not a bound on the true share - reads without usable sites can be NUMT reads too, and a typed read can be an mt haplotype sharing the NUMT's alleles |
| numt_copies, expected_numt_reads | NUMTs of the nuclear assembly whose mt-node walk (numts.tsv) makes this pairing, and the reads they can give: per copy the nuclear depth times the share of mt reads long enough to span the pairing (a copy the assembly collapses counts once, so it is low there). An audit of how much nuclear sequence could stand behind a cell, typed or not; it changes no count |

## states.tsv — one row per repeat unit (R, Z) and component

A unit's pairings form an entry x exit table over its major ports (ports with >= 1 % of the unit's reads and
>= 3 reads). Component 0 is that whole table. When the major pairings fall into separate groups (e.g. a passage
that never mixes next to a sub-table that mixes freely), components 1, 2, ... are those groups on their own:
they are parts of component 0, so their reads must not be added to it.

| Column | Meaning |
|---|---|
| unit, component | R / Z id, component index |
| bipartite | 1 if the ports split into two sides (entries, exits) with every pairing across |
| side_a_ports, side_b_ports | the ports of each side |
| reads | mt reads in the component's table |
| same_side_reads | mt reads pairing two ports of one side |
| partial_reads | mt reads entering the component through one of its ports and ending inside (each read once; junctions.tsv counts all ports of the unit, so it can be larger) |
| major_share | share of the reads on the best set of pairings using every port at most once (maximum-weight matching; 1 = each entry has its own exit) |
| cramers_v, v_lo, v_hi | bias-corrected Cramer's V of the table with a resampled 95 % interval: 0 = entries and exits freely mixed, near 1 = strong association (each entry mostly leads to one exit; one-to-one only when major_share is also near 1); a component-0 V can hide a freely mixing sub-table, see components >= 1 |
| odds_ratio, or_lo, or_hi | 2 x 2 tables: odds ratio with its 95 % Woolf interval |
| cells | the table: `port_a|port_b:reads,...` |

## linkage.tsv — one row per stratum

Two junction units U and V one read passes, joined by the same route: is the port a read came from at U
associated with the port it went to at V?

| Column | Meaning |
|---|---|
| unit_a, unit_b | the two units |
| near_a, near_b | the port of each unit toward the other |
| route, route_bp | the walk between them and its length (`-` when adjacent) |
| all_reads | reads in the stratum |
| testable | 1 when both far sides have >= 2 ports with >= 3 reads |
| far_ports_a, far_ports_b | the far ports compared |
| reads | reads in the tested table |
| cramers_v, v_lo, v_hi, chi2_p, odds_ratio, or_lo, or_hi | association of the far ports, as in states.tsv; chi2_p in scientific notation |
| cells | the table: `far_a|far_b:reads,...` |

## circuits.tsv — one row per circuit

circuits.fa holds the sequences of the layer-0 circuits; any other: `mw circuit OUT C12 C40 > seqs.fa`.

| Column | Meaning |
|---|---|
| circuit | C id, ordered by layer, then length (descending) |
| bp | circular length |
| layer | minor transitions used (0 = only major pairings). Layer-0 circuits are stable across depth; the number of higher-layer circuits grows with depth (more rare pairings reach 3 reads) and combinatorially with them |
| compound | 1 if it walks some segment twice the same way: cut there it is two smaller circuits using the same transitions, so no read tells it from that pair |
| long_stems | L units whose whole stem it walks (the pairing there is assumed, not measured) |
| share_ref | reference molar share: the mixture of circuits most likely to give the pairing counts (maximum likelihood); a reference value only, 0.0000 does not mean absent (mitoweaver.json results.circuits: share_fit, the factor by which each count's ~2 SE tolerance must widen before some mixture meets every count; share_unpassed_groups, counts no circuit passes, left out of the fit) |
| segments | single-copy segments walked |
| junction_passages | junction events per lap: passages through R and Z units and crossings of L forks |
| phased, untestable, zero | pairs of consecutive junction events along the circuit: made together by reads / no read spans both (not tested) / reads span both but never made this combination |
| zero_expected, contradicted | reads expected in those zero cells under independence; 1 when they add up to >= 4.6 (P(all zero) < 1 %) |
| minor_transitions | the minor transitions it uses: `unit:from>to,...` |
| node_walk | the circuit as a walk |
| structural_key | canonical structural walk/context identity, shared by its concrete local allele choices; scoped to this named graph |
| share_prior | concrete row's explicit prior mass, separate from its fitted share_ref |
| share_class | exact model-column equivalence class within the structure; `.` when the legacy no-expansion solver is used |
| share_class_size, share_structure_classes | concrete rows in this exact class and exact classes in its structure (n_class and E_s in the prior) |
| variant_choices | JSON descriptions of the selected complete region-path options and external allele replacements |

`catalogue_structures.tsv` groups rows by `structural_key`; `layer`, `concrete_paths`, `share_ref` and `count_status`
report the structural layer, emitted concrete count, sum of concrete reference shares and completeness within
the bounded catalogue. A catalogue that passes the circuit limit lists every circuit of layers 0..L for the largest L
that fits and none above (`complete_through_layer` in mitoweaver.json; -1: layer 0 alone passes the limit and stays a
truncated listing); its rows of those layers are `complete`. `catalogue_variants.json` retains allele anchors, exact original-read supports, physical
extra exits, structural ownership, admitted/rejected inner options and unresolved cases. Concrete paths can differ
without adding structural walks; their local combinations are not whole-molecule allele phase. `circuits` and
`by_layer` retain their legacy meaning of concrete rows, while `structural_circuits` and `structural_by_layer`
count distinct structural keys. The samples table exports `layer0_structures` separately from `layer0_circuits`.
When truncated, both levels are counts seen so far, and no reference mixture is fitted.

With allele expansion, each structure has equal prior mass; each distinct exact Kp/KG observation-column class
within it has equal conditional mass; duplicate concrete realizations split that class mass. Thus
`share_prior = 1 / (number_of_structures * classes_in_this_structure * rows_in_this_class)`. Column equality
includes modelled zero cells and absolute passage multiplicity. The likelihood, feasibility thresholds and
observed read counts remain unchanged. Low-support or wholly unpassed groups excluded from fitting remain in
the diagnostic evidence. This prior resolves unidentifiable directions; it does not measure allele frequencies.

## catalogue_groups.tsv / catalogue_cells.tsv / catalogue_coverage.json

These diagnose coverage independently of mixture fitting. Only groups reaching the fit's existing minimum of
summed observed-cell support are included. A group is covered if any circuit passes any of its cells; an observed
cell is covered only if a circuit makes that exact port/route combination. Group coverage alone is insufficient.

| Column | Meaning |
|---|---|
| group_id, cell_id | hashes of the complete canonical keys; stable within the same named graph, not biological IDs across graph renumbering |
| group, kind, units, near_ports, route | display label, junction/linkage kind, units, near ports and the complete oriented route; display labels need not be unique |
| ports | the exact cell's event ports; junction pairs are unordered, linkage far ports follow the canonical group orientation |
| reads | cell table: distinct original read IDs; group table: summed cell votes |
| unique_reads, read_ids | group-level union size, or cell-level original support IDs |
| catalogue_circuits, example_circuit | concrete rows covering the group/cell, and the first covering C ID when one exists |
| status | covered, unpassed, or not_seen_in_truncated_catalogue |
| observed_cells, observed_cells_covered | observed combinations in the group and how many have exact catalogue coverage |
| blocking_reasons, blocking_reason_cell_counts | inspectable sufficient obstructions and counts by reason; unknown remains explicit |
| witness_search | per-cell finite visit-bound search status and the witness ID, if found |
| context_evidence | required junction events, inventory completeness and context proof references |
| transition_reuse | diagnostic search status and exact repeated-transition witness references |

`catalogue_coverage.json` retains all these records and the relaxed allowed-transition graph. An absent required
node or an acyclic required node in both orientations can prove exclusion under the current representation.
`visit_bound` instead includes a replayed closed node walk, transition supports, segment caps and visits, and exact
target cells. Only visit caps are relaxed: real transitions remain single-use and supported. Witnesses are diagnostic
and never enter the production catalogue or share fit. An exhausted search is incomplete, not negative evidence.

`mitoweaver.json results.circuits.catalogue_status` is complete/empty/truncated; all refer to the bounded catalogue, not
biological completeness. `coverage_status` is complete/partial. `unpassed_observed_cells`,
`unpassed_observed_cell_support` and `unpassed_observed_unique_reads` count exact uncovered cells, their summed votes
and the union of supporting IDs. They are null when enumeration is truncated; `coverage_not_seen_*` then records
only evidence not encountered so far. `visit_bound_cells` counts uncovered cells with certified cap counterexamples;
`visit_bound_witnesses` counts the diagnostic walks. `witness_search_status` and per-cell statuses distinguish a
completed search from budget exhaustion and cases not searched. No one of these states proves non-circular molecules.

`catalogue_context_graph.json` retains the oriented segment states, allowed transitions and concrete options,
event origins, directed strongly connected components and completeness guards used for context certificates.
Keep it with `catalogue_coverage.json`; `context_graph_evidence` records its SHA-256, byte size and schema version.
The circuits stage regenerates these diagnostics on each run, including resumes.

`required_junction_unrepresented` requires a complete origin inventory with no origin for a necessary junction
event. `required_junction_not_on_structural_cycle` requires a complete inventory whose origins all fail a cycle
condition even after relaxing visit caps and transition reuse. A linkage cell requires both endpoint junctions,
so either obstruction is sufficient. All orientations and allowed concrete alleles must be accounted for;
unresolved ownership or an external allele changing a region boundary prevents the affected inventory from proving
absence. Counts are `junction_context_unrepresented_cells`, `junction_context_noncyclic_cells` and
`junction_context_incomplete_cells`. These are nonexclusive evidence counts: each cell counts once per evidence
class, classes may overlap one another and an existing primary blocking reason, and their sum is not a count of
distinct cells. `context_evidence_count_scope` preserves this contract in JSON. They describe the current allowed
model, not biological absence. Examples
of rejected return paths and their full-read support are explanatory evidence, not unique-cause proofs.

`transition_reuse_bound_cells` requires a complete exclusion certificate and a legal, supported diagnostic closed
walk that replays the cell while repeating a transition. An exhaustive certificate removes caps and checks all
single-use real-transition walks, including cap-within walks and both directional inner representatives.
A finite `directional_cut` certificate applies to a key with exactly two directed arcs: every walk using the
key at most once belongs to at least one graph retaining only one of its directions. Each relaxed graph must
exclude a necessary junction using its complete origin inventory and recomputed SCCs. The matching positive
witness must repeat this same key. All other keys, caps and retained-direction reuse are unrestricted in these
relaxations. Ambiguous domains, truncated catalogues or malformed arc/origin identities cannot certify a cut.

`transition_cut_graphs` and `transition_cut_certificates` retain the two directional cases, full origin partitions,
SCCs and per-cell proof references. The cell's `certificate_kind` distinguishes `exhaustive_search` from
`directional_cut`. A successful cut does not relabel an earlier budget-limited `single_use` search as complete.
In the summary, `transition_cut_bound_cells` counts the cut-certified subset of `transition_reuse_bound_cells`,
and `transition_cut_certificates` counts the corresponding per-cell certificates.
A repeated-edge example alone, a budget-limited search or a search restricted to cap-exceeding walks does not
establish necessity. `transition_reuse_witnesses` counts the positive diagnostic walks. They never enter
`circuits.tsv`, its FASTA or mixture fitting; all production caps and transition-use rules remain in force.
Positive witnesses retain their segment visits and cap excesses: multiple catalogue constraints can exclude
the same cell, and a transition certificate does not imply that relaxing only that rule would admit the walk.

## core_genes.tsv / core_gene_hits.tsv / core_genes.json

Core-profile homology is scanned on final graph nodes, supported edge windows and local windows from actual carried
read walks. Missing tools or profiles fail the stage instead of being reported as absent genes. The 24 profile names
and thresholds are the existing Oatk definitions; no external mt or chromosome sequence is used.

| Column | Meaning |
|---|---|
| gene, sequence_status | profile name and present/partial/not_detected homologous-interval status |
| structure_status | connected, dead-end, mixed, or not_detected, separate from homology |
| status | convenience alias: dead-end for present homology supported only on dead ends, otherwise sequence_status |
| completeness | always not_established: homology does not certify intact CDS, function or a complete genome |
| model_length, best_hit_model_fraction, model_intervals | profile length, largest single-hit fraction and all credible model intervals; fractions have no completeness cutoff |
| hits, nodes, cross_node | retained hit IDs, carrying nodes and whether any credible hit crosses a node boundary |
| graph_candidate_hits, boundary_truncated_hits | credible hits supported only by a proposed graph join, or clipped at a query boundary |
| circuit_coverage | seen/not_seen in the enumerated catalogue, or not_assessed; not_seen under truncation is inconclusive |

The hit table retains `id`, `query`, model/query/envelope coordinates, strand, E-value, score, `credible`, clipping
flags, per-node `locations`, the exact oriented `walk`, `whole_walk_reads`, `join_exact`, `evidence`,
`node_end_reads` and `dead_end_nodes`. HMMER coordinates are 1-based inclusive; mapped node coordinates are 0-based
and end-exclusive. A cross-node hit is present only with an exact sequence join and at least three original reads
supporting its entire walk; otherwise it is partial. Such support comes from carried paths, not observed allele phase.
Repeated scanner windows may describe the same locus: hit counts are not gene-copy counts. `not_detected` is limited
to the scanned graph and windows and does not establish biological loss or transfer to the nucleus.

`core_gene_scan/` retains query FASTA, coordinate maps, scanner table and logs. `core_genes.json` records definitions,
scan settings, profile hash, evidence-file hashes and all hit records. Retain these beside the tables.

## projection.tsv — one row per node (projection.fa: the projection)

The projection is a coordinate system (every node laid out as many times as its copy number), not a molecule.

| Column | Meaning |
|---|---|
| node | mt graph node |
| status | placed, rare_branch (not laid out: below one copy), unplaced_K (a component the walk cannot reach) |
| coverage | per-copy coverage (1 = one copy) |
| copy_group, group_coverage | the nodes that must carry the same copies, and their coverage |
| copies | integer copies in the projection |
| copies_by | coverage (the target was met) or topology (the walk needs more passes than the coverage says) |
| fractional_excess | coverage above the written copies (extra copies carried by a share of the molecules) |

## observed_contexts.tsv — one row per observed cell no catalogue circuit passes

| Column | Meaning |
|---|---|
| cell_id, group_id, kind, units, ports | the observed cell (catalogue_cells.tsv) |
| observed_route | the local route its reads walk, outer port node to outer port node (the most common among its reads' own paths; reads reaching neither port are not counted) |
| route_reads, reads, molecules | reads walking exactly that route; all reads of the cell; distinct PacBio ZMWs among them (subreads of one molecule are not independent) |
| left_beyond, right_beyond | the nodes the reads continue into beyond the route (read_end: the read stops), top three with counts |
| catalogue_status, blocking_reasons | why no circuit passes (catalogue_coverage.json has the proofs) |
| closure_block | why the route does not come back: the cheapest return in the whole mt graph (all links, any pairing of a repeat region, excluded nodes), the route's single-copy nodes kept out. absent (every return needs an absent step); untested (the best needs an untested step, no absent one: closure undetermined); excluded (it needs a tip / rare / bubble node); unrepresented (a step with >= 3 reads and no catalogue transition); reuse (every step admitted, but the return walks a single-copy node or a transition twice); bound (every step admitted, nothing reused: the catalogue bounds block it, see blocking_reasons); route_reuse (a return exists only through the route's single-copy nodes); no_return (none in the graph); not_analysed (one-node route, or one ending in a repeat region) |
| reuse_alternative | the code of the best return when the route's single-copy nodes may be walked again, when cheaper; '.' otherwise |
| closure_detail | the return's non-admitted steps, `class unit ends reads/expected` separated by '; ' (unit: repeat region or 'link'; expected: reads random joining of the reads at the two ends would give, (la - n)(lb - n) / 2T in a region spanned by T reads). A step is absent when n < 3 and P(<= n) < 1 % (Poisson): absent at that share; a state rarer than ~4.6 / T could still give no read. Otherwise untested. `twice X`: what the return walks twice |
| return_route | the return's nodes, after the route's last node and before its first ('.': the ends link directly) |
| topology, share_ref | undetermined and NA: a supported local route the circuit model does not close; a read end or a missing return is no evidence of a linear or branched molecule |

## reads.tsv — one row per candidate read

| Column | Meaning |
|---|---|
| read | read name |
| source | mt (>= 90 % of the read explained by mt sequence); nuclear_flank (>= 500 bp explained by the nuclear assembly and not by mt); nuclear_haplotype (>= 3 kb shared, >= 0.5 fewer edits per kb on the nuclear side); nuclear_numt (taken for mt by the rules before, but carrying a NUMT's alleles at >= 2 of its valid sites and the mt allele at none: site_call numt_strong; out of the mt graph, 0.9.19); unexplained (aligned to mt but < 90 % explained: the current rules decide no source); unaligned |
| nuc_only_bp | bases explained by the nuclear assembly and not by mt sequence |
| shared_bp | bases explained by mt sequence that also align to the nuclear assembly |
| mt_edits_kb, nuc_edits_kb | edits per kb on the shared bases, mt side and nuclear side |
| site_call | NUMT allele typing (a numt_strong read the source score took for mt becomes source nuclear_numt when it lies within the NUMT, < 500 bp outside the stretch it shares with the nuclear assembly; the other calls do not change the source): numt_strong = the alleles of one NUMT of the nuclear assembly at >= 2 of its sites and no other allele there; numt_weak = at 1; mixed = NUMT and other alleles; mt_sites = the mt allele only; no_sites = no usable site covered. Equal sequence cannot be told apart: an mt haplotype carrying a NUMT's alleles types as that NUMT. Sites and exclusions: work/source/numt_sites.tsv |
| site_numt, numt_alleles, mt_alleles | the NUMT (nuclear contig:start) the call refers to, and the read's sites with its allele and with the mt allele |

"Explained" means inside an alignment and inside some 100-bp window of it with <= 1 edit. A read below ~98.3 % identity to mt sequence is not explained enough to be mt; closer copies (recent NUMTs) are told apart only by the nuclear assembly.

`mitoweaver.json results.source_qc` records `nuclear_depth`, `mt_per_copy_depth`, their ratio, and
`status`: `not_separated` when the mt estimate lies within the existing <= 2 x nuclear-depth QC band,
`separated` when it is above that band, or `unknown` when either estimate is unavailable. These are point
estimates, not statistical confidence intervals. `mw samples` exports this as `source_depth_status`.
When depths are not separated, normal mt sequence can also receive a nuclear-level flag: report source
ambiguity, not a NUMT assignment. Even with separated estimates, a low-depth node needs nuclear-flank and
sequence evidence to establish its source. This diagnosis does not change read classifications or remove nodes.

## evidence/ — observed and carried read paths

Retain this directory with the results even if `work/` is removed. It covers the mt graph input reads,
not all candidate or raw reads. `manifest.json` records the coordinate systems, file sizes and SHA-256
checksums. Before any audit, require this manifest and verify every listed file's size and hash. An
interrupted export may have replaced only some files; the mismatches identify an incomplete bundle.

| File | Meaning |
|---|---|
| observed/read_paths.tsv | `read`, `path`, `read_coords`: each read's retained landmark observations before bubble carrying or path filling; `.` means no retained landmarks |
| observed/unitig_landmarks.tsv | maps `(unitig, rank)` to a landmark `vertex` and `orient`; `length` is the vertex length, while `pos_start/pos_end` locate it in the unitig |
| observed/arcs.tsv, observed/unitigs.fa, observed/build.json | original landmark graph connections, unitig sequences and build settings needed to interpret the observations |
| carried/read_nodes.tsv | `read`, `path`: oriented nodes of the simplified graph; `|` separates disconnected pieces and `.` means no node path |
| carried/node_states.tsv, carried/graph.gfa, carried/summary.json | simplified nodes' landmark states, their graph and simplification summary |

An observed `path` consists of semicolon-separated runs such as `n12+:0-4,7-9`; ranks are inclusive and
may descend on reverse runs. `read_coords` gives corresponding raw-read coordinate spans (0-based,
end exclusive). A landmark state is `2 * vertex + orient`; a reverse run flips its low bit. Carried `u*`
nodes map to these states through `node_states.tsv`; decode a `uN-` by reversing the stored state list and
flipping each state's low bit (XOR 1). Neither set of names is the final mt graph's `m*` names.

Carried paths include bubble replacement and filled landmark dropouts. They must not be used as evidence
that the original read observed a particular sequence allele or allele combination. Use observed landmarks
and the original reads for such questions; retained landmarks alone are not complete base calls.

### evidence/bubbles/ — per-pop observations and actual carry

This bundle is covered by `evidence/manifest.json`. Its own `schema.json` defines every field and the exact joins.
`raw_events.tsv` / `raw_carries.tsv` are the native tables, reproduced by the Python specification. Event IDs refer
to individual simplification actions in one build, not independent genomic loci.

| File | Meaning |
|---|---|
| events.tsv / events.jsonl | every fork/merge, weak/major first edge and selected witness path, stored support, observed support, carry eligibility/counts and conservative sequence-difference evidence |
| support_groups.tsv | each first-edge, anchored or exact-witness support definition and its observation_set |
| support_reads.tsv.gz | lossless gzip TSV mapping observation_set to integer read_index and relative direction (+/-/both) |
| reads.tsv | read_index to exact original ID and recognized standard PacBio movie/ZMW; unknown names are never merged |
| carries.tsv | actual event/read/direction replacements; start/end are 0-based, end-exclusive indices of the original retained-landmark path, not nucleotide coordinates |
| relations.jsonl | shared anchors/arcs and candidate nesting groups; overlapping events are not independent physical loci |
| sequences.fa | spellable representative graph witness sequences; unavailable or inconsistent sequences are explicitly unknown |
| summary.json / schema.json | aggregate counters, complete definitions, provenance and evidence limits |

Join `events.jsonl observed.<feature>.support_group` to support_groups, then observation_set to the compressed
membership table and read_index to reads.tsv. Equality-based storage sharing preserves all events and all original
read/direction memberships; read-dictionary membership alone is not evidence supporting an event. Sequence phase
must not be inferred from carry or from selected graph paths, which can combine edges from different reads.
First-edge observations, spans with both anchors, and exact full-witness matches are separate support measures.
ZMW support and conflicting weak/major calls are reported separately from read-ID counts; a recognized ZMW is not
proof of an independent biological molecule. Representative sequence differences are not consensus variant calls.

`high_support_popped_forks` counts distinct unoriented fork vertices with weak first-edge support >=50 and
weak/major >=0.2. `bubble_loci` in the samples table remains a legacy alias. `bubble_max_share` is the largest
weak/major ratio among >=50-read weak branches, not a fraction of all reads. QC requests review at >=3 qualifying
forks or one qualifying fork with ratio >=0.8; it does not assign a mechanism or change topology.

`weak_span_bp` and `major_span_bp` use the complete selected fork-to-merge witnesses, including both anchors and
the first edge: the first vertex length plus every following vertex length + gap - overlap. Signed edge offsets
are retained for this coordinate calculation. The two spans must be positive and differ by at most 100 bp for a
pop candidate; the separately retained nonnegative reach distances still govern bounded search and ordering.
`bubble_invalid_coordinate_candidates` counts candidate common merges rejected for nonpositive complete spans.

## bait_candidates.json / bait_candidates.tsv / supplemental_baits.fa

Primary selected Oatk mt/pt contigs remain separate from combined recruitment bait. Supplemental sequences come
only from that sample attempt's mitochondrial graph, provide a credible new core-profile/model interval, and do
not also belong to its plastid graph. The ledger records accepted/rejected/unavailable decisions, reasons,
attempt/factor, node/sequence identity, coordinates, existing-contig membership and new intervals. Equivalent
forward/reverse sequences share one bait while retaining all provenance. The source classifier still evaluates
every read, and nuclear eligibility uses only the primary mt/pt contigs. Extra bait is not an origin assignment,
complete gene or direct addition to final topology. Selected-bait, supplemental-interval and final-graph counts
must not be interchanged. Explicit --mt/--pt inputs have no inferred Oatk artifacts.

Oatk attempt reuse verifies raw absolute path/size/nanosecond mtime, fixed settings, tool and profile content, and
output content hashes. Metadata-preserving edits to raw inputs are outside that fingerprint contract. Legacy
attempts without matching provenance are rerun; merely finding old contigs is insufficient.

## Local gap-extension diagnostics

`mitoweaver.json stages.source.result.extension` records the per-round status and reason, candidate/one-gap read
counts, actual source-support requirement and build-cache outcome. Fixed-k local builds accept fewer than 100
reads, but the top-level mitochondrial build and automatic-k safeguards retain their existing minimum. Every
new node still needs the existing nuclear-copy-corrected depth, plastid and already-explained-mt checks.

`work/source/extendN/gap_reads.tsv` records `read`, `bp`, `large_gaps`, `gap_start`, `gap_end`, `left_good_bp`,
`right_good_bp`, `accepted` and `reason`. Gap coordinates are zero-based and end-exclusive. Explained flank
lengths count the union of credible mt-alignment intervals on each side; coordinate tails and overlapping
alignments cannot supply invented support. `new_sequence.tsv` records per node: bp; reads (one-gap reads through
it: reads joining it to mt on both sides); depth (median per-base depth of the candidate reads aligned to it at
>= 99 % identity); nuclear_copies (in the assembly); nuclear_bound (the most reads c + 1 nuclear copies plausibly give,
one more than the assembly holds for a copy it merged: P(Poisson((c + 1) x D) > bound) < 0.001), held against the
depth; span_fraction (the share of candidate-read bases in reads long enough to span the node and 500 bp on each
side) and join_bound (the same bound on (c + 1) x D x span_fraction), held against the joining reads; plastid / mt
explained fractions; reason (accepted, or any of few_reads_join_it_to_mt, depth_within_nuclear_copies,
plastid_explained, already_mt_explained; nuclear_or_minor_mt: both counts above c copies but within c + 1, depth
cannot tell a merged nuclear copy from a low-abundance mt molecule, not added). depth is NA when no read aligns to
the node (minimap2 does not align to <= ~250 bp): the joining reads alone decide. A node is accepted only when
its depth exceeds nuclear_bound and its joining reads exceed join_bound; a round runs only when its one-gap reads exceed the bound of one copy spanning the shortest gap (gate_span_fraction in mitoweaver.json extension rounds). span_fraction uses the node's width: the median gap of the reads through it, at least the node's length.
Unknown or invalid nuclear depth, insufficient possible source support and a valid empty local graph are
explicit skipped states. A constructed node rejected by source checks is not recovered mt sequence.

## plastid.fa / plastid.gfa

The plastid as Oatk assembled it (MitoWeaver does not rebuild it): the contigs (header: Oatk's name, length, circular=true/false, path) and, when Oatk ran within MitoWeaver, its graph (rice: two single-copy regions and the inverted repeat, the two orientations of the small single-copy region both linked).

## numts.tsv — one row per NUMT locus of the sample's nuclear assembly

Stretches of the assembly (contigs with >= 100 kb of non-organelle sequence) aligning to mt graph nodes (>= 500 bp,
>= 80 %), merged within 5 kb.

| Column | Meaning |
|---|---|
| numt | U id, longest first |
| contig, start, end, bp | place in the nuclear assembly (0-based, end exclusive) |
| mt_bp | bases of the locus aligned to mt nodes |
| identity | identity to mt over the aligned bases (young insertions are close to 1) |
| longest_exact_bp | longest run with no difference from mt (reported, not a flag: 5-6 kb runs occur in read-confirmed NUMTs) |
| mt_nodes | the mt nodes it carries, in assembly order, with orientation |
| reads_left_edge, reads_right_edge | candidate reads whose alignment crosses the edge with >= 1 kb on both sides (the NUMT and its chromosome on one molecule) |
| flags | unanchored: no read crosses either edge |

mitoweaver.json results.assembly also counts the organelle contigs of the assembly (>= 50 % organelle sequence), which
are set aside (hifiasm assembles the abundant mt and pt reads too).

numts.tsv is the per-node audit behind pairings.tsv's expected_numt_reads. To count, compare or place NUMTs use
numt_catalogue.tsv (mw samples: catalogue_numts, catalogue_numts_supported, catalogue_diverged_5pct; numts and
numt_kb keep their old meaning, this table).

## numt_catalogue.tsv — one row per NUMT of the whole nuclear assembly

The whole assembly is aligned to the sample's mt (graph nodes and projection) and plastid with minimap2 asm20. The
search keeps secondaries within minimap2's limits (-N 100 -p 0.1) and cuts every alignment at indels >= 50 bp.
Alignments >= 300 bp at >= 80 % (1 - de) are used, and their pieces >= 100 bp kept. Where pieces overlap, each base
keeps the divergence of its best alignment; a merged span never takes one piece's identity. An mt base loses its
place to a plastid alignment at least as good there: plastid sequence that reached the nucleus through the mt.
mt stretches within 5 kb are merged; a NUMT needs >= 500 mt bases.

Boundary support uses the sample's candidate reads on the whole assembly: primary alignments, mapq >= 20, de <= 1 %
(HiFi) or 5 % (corrected CLR). de is minimap2's gap-compressed divergence, so a 1 kb deletion barely changes it;
the CIGAR is therefore checked as well. Each read ID counts once. cohort/ keeps numt_flanks.fa (up to 20 kb of
unmasked flank per side, organelle bases masked to N; only for NUMTs not on organelle contigs) and numt_seq.fa for
cohort steps.

| Column | Meaning |
|---|---|
| numt | C id, most mt bases first |
| contig, start, end, span_bp | place in the assembly (0-based, end exclusive): the outermost mt-aligned bases |
| mt_bp, pt_bp | bases aligned to mt (after the plastid subtraction) and to plastid within the span |
| identity_to_mt | 1 - de of the mt pieces against the sample's own mt, as a fraction 0-1, weighted by length. de is gap-compressed: indels count once, whatever their length. Older insertions are lower |
| mt_blocks | contiguous mt stretches merged into the NUMT |
| contig_length, contig_class | nuclear: >= 100 kb of the contig is not organelle. organelle_contig: shorter, and either >= 95 % organelle, or >= 50 % organelle with its mt pieces matching the sample's mt within 0.005 % (an organelle molecule the assembler kept). short_nuclear_contig: shorter, but mostly not organelle or clearly diverged. undetermined_contig: would be organelle_contig, but reads cross both NUMT boundaries (perhaps a young NUMT on a short contig) |
| reads_left_boundary, reads_right_boundary | reads whose CIGAR aligns >= 90 % of 1 kb on each side of the boundary with no indel >= 50 bp within 1 kb of it. A read that skips >= half of the NUMT with one deletion is an empty-site read and never counts |
| reads_whole | such reads aligned across the whole NUMT plus 1 kb on each side with no indel >= 50 bp inside it |
| depth_left_flank, depth_right_flank | reads whose alignment covers the point 5 kb outside each boundary with >= 1 kb on both sides of it (candidate reads only: a floor, not the nuclear depth) |
| support_class | both: >= 2 reads at each boundary. contig_end_one_side: one boundary within 1 kb of the contig end (untestable), the other supported. one_side. none. A contig join that misplaced mt sequence into a nuclear contig has no read across it |
| left_flank_bp, right_flank_bp | unmasked flank bases (cohort/numt_flanks.fa holds flanks >= 2 kb; shorter ones cannot place a site) |

## orfs.tsv — one row per distinct ORF of the mt graph

These are DNA ORFs: ATG .. standard stop, >= 70 codons (stop excluded), both strands. Each frame starts at the first
ATG after a stop, so internal ATGs are not reported on their own, and N reads as X. RNA editing is not modelled.
Plant mt editing can create starts (ACG -> AUG) and stops, so the mature protein, its length and its TM score can
differ, and an ORF missing here may exist after editing.

ORFs are called on graph windows: every node on its own, and the last 1,600 bp of each oriented node followed by
every path of successors up to 1,600 bp (at most 200 paths per start, 12 links deep). Successors are placed by
position, as in the graph's own spelling: a node shorter than its overlap lies inside what is already spelled.
Calling on the graph rather than projection.fa avoids two errors of the projection walk: missed ORFs across links it
does not take, and invented ORFs across joins no read makes. The search is bounded: mitoweaver.json results.orfs.search
counts starts that hit the path limit and paths cut at the depth limit. An ORF longer than the window can be missed,
so a missing ORF is not shown absent.

Each sequence is reported once, at its first window; single-node windows come first. Reads come from minimap2 with
-N 200 -p 0.5: secondaries are kept within those limits so near-identical variants do not compete for reads.

| Column | Meaning |
|---|---|
| orf | O id, longest first |
| codons | length in codons (stop excluded) |
| kd_max, tm_like | highest Kyte-Doolittle mean over 19 residues; tm_like 1 when > 1.6 (a membrane-spanning stretch, as in most CMS proteins) |
| spans_link | 1 when the reported copy crosses a link of the graph |
| any_copy_spans_link | 1 when any copy of this sequence crosses a link (spans_link 0 does not exclude other copies across links) |
| link_junctions | the links the reported copy crosses, as ORF-coordinate intervals lo-hi (the two nodes' overlap; a point for overlap 0), ';'-separated; '.' for none |
| walk, walk_start, walk_end, strand | the window (a node, or u+>v->... with orientations), the ORF's place on the window text (0-based, end exclusive, stop codon included) and strand |
| node_coords | the same bases as node intervals: node+orientation:start-end in forward node coordinates, in window order |
| reads_homologous | candidate reads with one alignment spanning >= 95 % of the ORF at >= 95 % identity. A variant with a deletion still counts: homology, not this ORF |
| reads_structure | candidate reads whose CIGAR aligns >= 95 % of the ORF's bases with no indel >= 10 bp inside it, aligned 30 bp past each link it crosses on both sides: reads of this ORF |
| mt_reads_structure | of them, reads of source mt |
| other_source_reads | the others by source (nuclear_flank:3,unexplained:1; nuclear copies, never counted as cytoplasm) |
| dose_per_1000_mt | mt_reads_structure per 1,000 mt reads of the sample |
| read_supported | 1 when >= 5 mt structure reads and >= 10 per 1,000 mt reads. An empirical screen for main-genome ORFs, not a proof of stoichiometry: the dose also depends on genome size, read length and ORF length |
| nt, protein | the ORF's sequence and its translation |

## mw chimeric — chimeric_orfs.tsv (cohort; one row per candidate ORF of a target sample)

`mw chimeric -r REFERENCE_LIST OUT1 [OUT2 ...] > chimeric_orfs.tsv` takes the read_supported ORFs of each target
and compares them with a reference set of normal cytoplasms that the user chooses (MitoWeaver output directories, one per
line). The reference should cover the targets' lineage, or population divergence alone makes ORFs absent. Samples
are identified by directory, not by name. A target listed as a reference is never compared with itself, in either
the graph test or the read test.

An ORF is kept when >= 60 bp of it has no >= 95 % hit to the reference graph nodes, or when no reference graph window
has the whole ORF (one blastn HSP over >= 95 % of it at >= 95 % identity, <= 10 gap bases). The table is a candidate
list. Kept ORFs of all targets are grouped into families by single linkage: blastn >= 90 % identity over >= 80 % of
the shorter. Needs BLAST+ and minimap2. The command exits with 1 when a reference read check failed; the table is
still written, and each row records the failure.

| Column | Meaning |
|---|---|
| family | F id, most carrier samples first |
| sample, orf | the target sample and its orfs.tsv id |
| codons, kd_max, tm_like, spans_link, link_junctions, mt_reads_structure, dose_per_1000_mt, nt, protein | from orfs.tsv |
| hom80_bp, id95_bp | ORF bases covered by hits >= 40 bp at >= 80 % / >= 95 % identity to reference nodes (local homology, pooled over all references) |
| absent_bp, novel_bp | length - id95_bp; length - hom80_bp (no recognisable reference homology) |
| complete_in_reference_graphs | references whose graph has the whole ORF; '.' for none |
| chimeric | 1 when hom80_bp >= 60 and novel_bp >= 60: part from the normal mt, part from nowhere in it |
| rearranged | 1 when every part has reference homology (novel_bp < 60) but no reference graph has the whole ORF: a new join of existing pieces |
| in_reference_by_reads | references whose own candidate reads carry the ORF's structure at the main-genome screen level (the read_supported rule) although their graph does not show it. Such an ORF is not cytoplasm-specific. '.' means checked and not detected in every checked reference |
| reference_reads_unchecked | references whose reads could not be checked, with the reason (no_candidate_reads: work/candidates.fa deleted; minimap2_failed) |

## junctions.tsv: min_detectable_minor (graph QC, 0.9.20)

min_detectable_minor is the smallest minor share f such that a unit's spanning_reads N give P(Binomial(N, f) >= 3) >=
0.95. It assumes independent molecules and no nuclear background: 5 % needs about 124 spanning reads, and 1 % about
628. NUMT background (pairings.tsv expected_numt_reads) raises the need. NA means fewer than 3 spanning reads. A
minor share below it can be absent from the counts by chance alone.

## mitoweaver.json results.graph_qc

The QC flags; it never drops data. Its input is numt_catalogue.tsv, excluding organelle contigs: n80 NUMT loci, f5
the fraction at identity_to_mt <= 0.95, f5_bp the same weighted by mt bases. graph_bp is the mt graph's sequence
(repeats once).

Rules (initial rice values, set to catch order-of-magnitude anomalies; not a measured specificity):
- strong_nuclear: n80 >= 1000 and f5 >= 0.80.
- moderate_nuclear: n80 >= 500 and f5 >= 0.50, or n80 >= 200 and f5 >= 0.80.
- short_graph: graph < 300 kb (--graph-min-kb); severe_short_graph below 250 kb.
- joint_moderate_and_short: moderate_nuclear plus a short graph counts as strong.

status:
- provisional (strong): repeat states and circuits are not to be interpreted until the sources are resolved and the
  graph rebuilt;
- review (moderate or a short graph);
- pass;
- unknown (no catalogue).

High divergence alone does not prove false NUMTs, and a short graph alone does not prove contamination.
units_without_5pct_minor_power counts junction units whose min_detectable_minor is above 5 % or NA.

## depth_sensitivity.tsv — one row per depth-based decision and other estimate of the nuclear depth

The nuclear depth D (results.reads.nuclear_depth) is the reads one copy of the nuclear assembly gets: the length-weighted
median of hifiasm's contig read depth (rd) when mw assemble made the assembly (the depth per assembled copy: both
haplotypes of a heterozygous genome, accurate reads only), otherwise (raw - organelle bases) / assembly length. The
other estimates (contig_read_depth, raw_over_assembly, hifiasm_kmer_peak when the histogram has a peak there) are
recorded in results.reads.nuclear_depth_basis. Every rule that uses D is re-evaluated at each other
estimate; mitoweaver.json results.depth_sensitivity gives the estimates, decisions_hold_for (the D interval in which every
rule gives the reported outcome: between low and high, null = open; at an endpoint itself a rule may already differ) and sensitive (the decisions that change).

| Column | Meaning |
|---|---|
| decision | new_sequence_round<k> (nodes a gap-filling round accepts: joining reads above join_bound, per-base depth above nuclear_bound, see new_sequence.tsv; the round runs with one-gap reads above nuclear_bound(D x gate_span_fraction); a first round that did not run at D but would run at the estimate is rebuilt there, work/source/depth_<estimate>/); numt_sites (sites the validity cap keeps, reads typed numt_strong; the reads whose call changes: work/source/numt_depth_calls.tsv); pairings_mt_share (pairings.tsv mt_share with that typing: the mt reads it would type numt_strong leave, reads numt_strong only at D are counted as returning); expected_numt_reads (proportional to D) |
| estimate, nuclear_depth | the other estimate (contig_read_depth, raw_over_assembly, hifiasm_kmer_peak) and its value |
| outcome | same, changed, unevaluated (a round after one that changes, or a rebuild that failed), scaled, not_applicable (no NUMT sites) |
| detail | the outcome at the estimate beside the outcome at D |

## mitoweaver.json

`mitoweaver` (version, revision), `sample`, `command`, `programs` (the version of every program used), `parameters`, `inputs` (path, bytes, mtime of each input),
`stages` (per stage: status done / failed / running, seconds, result, error; a stage marked reused was not
rerun), `results` (reads, plastid, assembly, mt_graph, path_evidence, bubble_audit, bubble_qc, source_qc, core_genes,
junctions, circuits: the key numbers), `warnings` (everything a reader
must know before trusting the tables).

The top-level `status` records the last state written. A run left at `running`
may have been interrupted. A stage failure sets `failed`. A stop before graph
construction sets `candidate_inflation`. The run reaches `done` after reporting.

### results.candidate_qc

| Field | Meaning |
|---|---|
| `status`, `reasons` | `pass`, `not_evaluated` or `candidate_inflation`, with the list of exceeded limits. An override preserves the QC result. |
| `candidate_reads`, `candidate_bases` | FASTA records and bases after recruitment or from the supplied candidate file |
| `raw_reads`, `raw_bases` | Input totals when available. A missing value is null. |
| `fraction`, `read_fraction` | Candidate share of input bases and, when both read counts are available, of reads |
| `nuclear_depth`, `mb_per_x` | Nuclear coverage estimate and candidate megabases divided by that estimate |
| `rule` | Use `mb_per_x` when depth is known, otherwise `fraction` when the input base count is known. Null means neither ratio could be computed. |
| `max_mb_per_x`, `max_fraction`, `max_bases` | Ratio thresholds and the optional independent limit on total candidate bases |
| `mt_signal_weak` | Oatk assembled at its lowest coverage floor. This flag alone does not stop a run. |

## work/source/nuclear_contigs.tsv

| Column | Meaning |
|---|---|
| `contig`, `length` | Assembly sequence name and length in bp |
| `organelle_fraction` | Fraction covered by the union of matches to organelle contigs |
| `eligible`, `decision` | Whether the contig entered the nuclear comparison and the classification behind that choice |
| `core_genes_in_unmatched_part` | Distinct core gene profiles found in the scanned unmatched intervals |
| `unmatched_bp`, `core_genes_per_100kb_unmatched` | Total length of those intervals and distinct gene count per 100 kb |
| `longest_end_without_mt_evidence_bp` | Longer terminal stretch beyond all organelle matches and core hits |
| `core_genes_absent_from_organelle_contigs` | Profiles in the unmatched intervals with no hit in the organelle contigs, or a dot if none or unassessed |

## samples.tsv

`mw samples` writes one row per supplied directory. Check the status before
interpreting counts. Older runs without a top-level status use the stage records.

| Column | Meaning |
|---|---|
| `sample`, `mitoweaver` | Sample name and software version |
| `status` | Last recorded run state, or `no mitoweaver.json` if metadata is missing |
| `mt_reads`, `unexplained_reads` | Reads used in the mt graph and candidates without a source assignment |
| `nuclear_depth`, `extension_bp` | Estimated depth per nuclear copy and total accepted extension length |
| `graph_bp`, `nodes`, `links` | Reported graph length, node count and link count |
| `repeat_regions`, `zero_length`, `long_stems` | Counts of R, Z and L units |
| `tips`, `rare_nodes`, `variants`, `rare_links` | Counts of T, N, V and J units |
| `nuclear_level_bp` | Total length of nodes at nuclear depth |
| `numts`, `numt_kb`, `organelle_contig_kb` | Assembly-based NUMT count, NUMT length and organelle contig length in kb |
| `catalogue_numts`, `catalogue_numts_supported`, `catalogue_diverged_5pct` | Catalogue loci, loci supported at both boundaries and loci at least 5% diverged |
| `graph_qc`, `source_depth_status` | Graph review outcome and separation of mt and nuclear depths |
| `layer0_circuits`, `layer0_lengths_kb` | Concrete walks with no minor transitions and their individual lengths |
| `transitions_major`, `transitions_minor` | Counts of major and minor transitions |
| `circuits`, `compound`, `contradicted` | All enumerated circuits, those repeating an oriented segment and those contradicted by phase evidence |
| `share_fit`, `unpassed_groups` | Reference fit statistic and count groups traversed by no enumerated circuit |
| `high_support_popped_forks`, `bubble_loci` | Forks with high-support removed branches and the legacy alias for that count |
| `bubble_max_share`, `bubble_review_status` | Largest qualifying weak-to-major support ratio and the fork review outcome |
| `catalogue_status`, `coverage_status` | Enumeration outcome and coverage of observed cells by the catalogue |
| `unpassed_observed_cells`, `unpassed_observed_unique_reads` | Uncovered observed cells and distinct reads supporting them |
| `visit_bound_cells`, `witness_search_status` | Cells affected by visit limits and the outcome of the search for supporting walks |
| `structural_circuits`, `layer0_structures` | Distinct structural walks overall and in layer 0 after grouping allele paths |
| `variant_representation_status` | Completeness of variant representation in the catalogue |
| `core_present`, `core_partial` | Core profiles with present and partial sequence evidence |
| `core_not_detected`, `core_dead_end` | Profiles without detected evidence and profiles on dead-end nodes |
| `warnings`, `check` | Warning count and review items. A completed run can still show `candidate_inflation (override)` or `mt_signal_weak`. |
