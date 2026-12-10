# CedarGrove 0.1.0

## Algorithm

CedarGrove infers root-level protein orthogroups from protein similarity and genome membership. It is an original C++17 CPU implementation. Genome filenames and protein identifiers are opaque labels. Inference uses no taxonomy, supplied tree, reference assignments, pretrained model, or network service.

### Homology search

The uncompressed tar is read directly, without extraction. Each FASTA member defines a genome; the first whitespace-delimited header token defines a protein ID. Sequence case is ignored, U maps to C, and O maps to K. Other nonstandard letters do not seed matches and receive substitution score -2. Nonletter sequence characters are ignored. The reader supports ordinary tar headers, GNU long names, and PAX path metadata. IDs are checked for uniqueness.

Seeds use the reduced alphabet `A C DE FWY G H ILMV KR NQ P S T`. Two six-residue patterns select offsets `0,1,2,3,4,5` and `0,1,3,4,6,7`; a contiguous five-residue pattern adds sensitivity. A seed needs at least three distinct reduced letters, with no letter occurring more than three times. Below 20,000 proteins all surviving seeds are indexed; otherwise deterministic bottom-hash selection retains at most 320 seed occurrences per protein. This resource policy depends only on input size.

An inverted index stores protein and position postings. A query counts each seed once per target, discounts frequent words, and divides its accumulated vote by `(min(lengths)+50)^0.35`. Five-residue words receive 0.3 times the vote of six-residue words. The posting scan threshold is `max(200,min(1200,N/3))`. More frequent words with posting count at most `N/8` contribute an evenly spaced deterministic sample of at most 64 postings, or 192 in rescue. Still more frequent words are suppressed. Frequency counts include repeated positions, making the filter conservative for repetitive proteins.

Each query retains 80 to 128 candidates, depending on genome count, plus its best candidate in each of at most 24 evenly spaced genome landmarks. Symmetrically nominated pairs are aligned once. Up to twelve seed diagonals are screened by ungapped BLOSUM62 local scores; score 35 nominates a gapped comparison. Nearby repeated seed diagonals determine an alignment band with minimum half-width 40.

The local alignment recurrence uses affine gaps: opening cost 11, extension cost 1. Start coordinates propagate with scores to compute coverage without a traceback matrix. A composition correction subtracts `max(0,floor(expected_random_BLOSUM_score+0.9))` from substitution scores. It only affects sufficiently biased amino-acid compositions. Scalar and eight-lane AVX2 implementations share the scoring rule. Runtime CPU feature detection selects AVX2 when available; the scalar implementation supports other CPUs. OpenMP respects the requested thread count. Nothing runs on a GPU.

A hit needs normalized score `raw_score/sqrt(Lq*Lt) >= 0.22`. Its raw score floor is the larger of 45 and `40+6*log2(max(1,Lq*Lt/2500))`; rescue uses minimum 60. This logarithmic floor is a heuristic, not a calibrated E-value. Coverage must reach 30% of both sequences, or 80% of either sequence with raw score at least 60. Proteins lacking a cross-genome hit covering 30% of both sequences receive a second search with up to 480 candidates and a larger posting threshold. With a sketched index, rescue uses all query seeds and regenerates dense pair seeds for promising comparisons, including pairs rejected by the sparse ungapped filter.

### Root-level partitioning

Edges covering at least 30% of both proteins define provisional homology components. Best hits are stored sparsely per protein and target genome. Reciprocal best normalized hits provide genome-distance observations and conservative core groups. Cross-genome core edges must reach 90% of both relevant best-hit scores. Within-genome core edges must reach an available reciprocal-hit inclusion threshold. Core groups are intermediate anchors.

Genome distances are negative logarithms of alignment score divided by geometric-mean self-score. Self-score sums the BLOSUM62 diagonal, assigning 4 to an unknown residue. At most 128 deterministic reservoir observations are kept per observed genome pair. Average-linkage agglomeration of median distances produces a rooted genome guide; missing distances receive value 2. At most 512 landmark genomes enter this matrix. Other genomes attach beside their closest observed landmark. The guide is an estimate, not a claim of recovering the true species root.

Each homology component receives a neighbor-joining distance tree. Distances use the same negative-log self-score normalization. Unobserved distances default to 5. For components with more than 32 representatives, shortest available paths fill missing entries while measured distances remain unchanged. The guide ancestor of represented genomes defines the split being examined. A tree edge can be cut only when duplicated genome witnesses occur on both sides of that guide split. Cuts are ranked by shared-genome support, then balanced genome and protein support. The best cut is applied, and remaining tree pieces are reconsidered recursively. Lineage-restricted copies can therefore remain together while broadly shared older duplications are separated.

Components with at most 192 proteins use all leaves. Larger components use at most 192 representatives from core groups, prioritizing shared genomes, both guide sides, and multiple copies from selected genomes. A core represented by one tree partition transfers that assignment directly. When sampled leaves divide a core, these assignments are preserved; unsampled proteins follow strongest compatible bottleneck paths to labelled members. More than 64 core groups trigger a conservative core-partition fallback. There is no whole-dataset quadratic protein distance matrix or all-vs-all alignment step.

Finally, a singleton may attach to an established group if its best short-length-normalized hit is at least 0.55, exceeds the next group by at least 25%, and has support from two genomes (one in a two-genome input). An attachment cannot bridge established groups. Every remaining protein gets its own singleton group. A single input genome produces one singleton per protein.

### Scaling and determinism

For large inputs, the main seed cache and postings contain at most 320 occurrences per protein, requiring approximately 16 bytes per indexed occurrence across those two structures, plus offsets, protein data, candidates, graph storage and scratch space. Candidate budgets, posting samples, gene-tree matrices and the guide matrix are bounded. Per-thread query scratch storage is linear in protein count. The denser second search is restricted to proteins without an extensive cross-genome hit. Representative trees and graph fallback trade phylogenetic detail for bounded cost.

Parsing and index filling are serial. Seed generation, retrieval, alignments and component tree work are parallel. Fixed traversal, sorted edges, deterministic hashing and tie rules give reproducible output for a fixed input order. Sparse guide observations are stored in a map. There is no dense protein-by-genome best-hit array.

## Workflow

Build and run:

```sh
./orthologs/build.sh
./orthologs/run.sh proteomes.tar out.tsv 8
```

`build.sh` compiles `main.cpp` with g++, C++17, optimization and OpenMP, writing `cedar` inside the tool directory. The submission contains source rather than a prebuilt executable. `run.sh` locates its own directory and sets OpenMP settings. It also builds when the executable is absent; the benchmark's explicit build therefore keeps compilation outside the timed run. Runtime has no Python, third-party library, external sequence-program, or network dependency.

| File | Role |
| --- | --- |
| `run.sh`, `build.sh` | Three-argument entry point and local compilation |
| `main.cpp` | Seed indexing, sparse search, scalar alignment, rescue, output orchestration |
| `sequence.hpp` | BLOSUM62 data, alphabet encoding, composition summaries, tar/FASTA reader |
| `simd.hpp` | Runtime AVX2 dispatch and eight independent banded alignments |
| `partition.hpp` | Reciprocal graph, genome guide, bounded trees, duplication cuts, representative assignment and singleton attachment |
| `check_align.cpp` | Optional scalar/AVX2 equivalence check on an input archive |
| `tool.json` | CedarGrove 0.1.0 metadata; CPU/protein profile |

Input is a flat uncompressed `proteomes.tar`. Stages are reading, indexing, candidate retrieval, ungapped filtering, gapped scoring, rescue, guide/tree partitioning and singleton attachment. Output is a headerless TSV of `group_id` and `protein_id`, exactly one row per input protein in input order. Progress goes to stderr. Output parent directories are created when necessary. No intermediate runtime files are needed unless a development dump is requested.

The normal contract requires no environment overrides. Development controls include `CEDAR_SEEDS` (0 means all seeds), `CEDAR_SIMD`, `CEDAR_TREE_LIMIT`, `CEDAR_REP_LIMIT`, `CEDAR_GUIDE_LIMIT`, `CEDAR_MAX_POST`, `CEDAR_CANDIDATES`, `CEDAR_FULL`, `CEDAR_RATIO`, `CEDAR_COMPOSITION`, `CEDAR_RESCUE`, and score/coverage thresholds visible in source. `CEDAR_DUMP` writes scored edges and their ID mapping for inspection.

## References

These papers informed the methods and background research. All executable search, alignment, clustering and tree code was authored for this task. No competing program, implementation or external solver is called, linked or vendored.

- Henikoff S and Henikoff JG (1992). *Amino acid substitution matrices from protein blocks.* [doi:10.1073/pnas.89.22.10915](https://doi.org/10.1073/pnas.89.22.10915). BLOSUM62 scoring data.
- Smith TF and Waterman MS (1981). *Identification of common molecular subsequences.* [doi:10.1016/0022-2836(81)90087-5](https://doi.org/10.1016/0022-2836(81)90087-5). Local alignment recurrence.
- Gotoh O (1982). *An improved algorithm for matching biological sequences.* [doi:10.1016/0022-2836(82)90398-9](https://doi.org/10.1016/0022-2836(82)90398-9). Affine-gap recurrence.
- Saitou N and Nei M (1987). *The neighbor-joining method: a new method for reconstructing phylogenetic trees.* [doi:10.1093/oxfordjournals.molbev.a040454](https://doi.org/10.1093/oxfordjournals.molbev.a040454). Distance-tree criterion.
- Emms DM and Kelly S (2015). *OrthoFinder: solving fundamental biases in whole genome comparisons dramatically improves orthogroup inference accuracy.* [doi:10.1186/s13059-015-0721-2](https://doi.org/10.1186/s13059-015-0721-2). Background on length bias and reciprocal hits.
- Emms DM and Kelly S (2017). *STRIDE: Species Tree Root Inference from Gene Duplication Events.* [doi:10.1093/molbev/msx259](https://doi.org/10.1093/molbev/msx259). Background on duplication evidence and rooting; CedarGrove uses the guide/overlap procedure described above.

## Development results

Only supplied `../dev/mini/` sequences and truth were used: 626 proteins, six genomes and 100 scored reference families. `../TASK.md` and `../score.py` were read. Scores came from the official `score_run` function. Outputs, diagnostic binaries and score files were kept outside this submission directory in `work/`.

Final development validation recovered all 100 reference families exactly, with weighted precision, recall and F1 all 1.000. The default eight-thread run took 0.52 seconds and peaked at 68,920 KiB RSS; one thread took 3.92 seconds. These are individual end-to-end development-machine measurements, including archive reading and indexing, with compilation excluded. They are not hidden-benchmark measurements or repeated-run medians. One-thread, eight-thread and forced-scalar outputs were byte-identical.

The first reciprocal-component baseline scored F1 0.957990 in 3.37 seconds. Full-width alignment improved it to 0.960955 but took 17.50 seconds. Ungapped filtering reduced runtime, while fragment handling initially introduced false merges. Guide-aware cuts, separate attachment and rescue resolved the mini errors. An early sparse-seed configuration scored 0.927242; dense rescue and duplication witnesses across the guide split corrected that regression. Final sparse/representative checks also scored 1.000. Changes were selected using development data; perfect mini performance does not establish generalization.

A scalar/AVX2 checker compared 1,152 pairs of actual development proteins with varied bands and batch sizes. Scores and all four coordinates agreed. AddressSanitizer and UndefinedBehaviorSanitizer reported no problem in the development run. Reduced guide limits, frequent-word sampling, compressed trees and graph fallback were exercised through parameter overrides on these same sequences. This validates code paths, not large-panel performance.

### Commands and measured experiments

Commands were run from `work/`. Rebuilds used `./orthologs/build.sh`; historical rows reflect earlier source revisions. Each table command was wrapped as `/usr/bin/time -v COMMAND > STEM.stdout 2> STEM.log`, with `STEM` from the first column. Scoring time was excluded.

| Stem | Timed command | Weighted F1 | Wall time | Peak RSS (KiB) |
| --- | --- | ---: | ---: | ---: |
| baseline | `env CEDAR_DUMP=baseline.edges ./orthologs/run.sh ../dev/mini/proteomes.tar baseline.tsv 8` | 0.957990 | 0:03.37 | 55800 |
| full | `env CEDAR_FULL=1 CEDAR_DUMP=full.edges ./orthologs/run.sh ../dev/mini/proteomes.tar full.tsv 8` | 0.960955 | 0:17.50 | 55896 |
| seeded | `env CEDAR_DUMP=seeded.edges ./orthologs/run.sh ../dev/mini/proteomes.tar seeded.tsv 8` | 0.941268 | 0:00.41 | 61280 |
| treecpp | `env CEDAR_DUMP=treecpp.edges ./orthologs/run.sh ../dev/mini/proteomes.tar treecpp.tsv 8` | 0.998400 | 0:00.68 | 68956 |
| bounded | `env CEDAR_SEEDS=320 CEDAR_TREE_LIMIT=16 CEDAR_REP_LIMIT=32 ./orthologs/run.sh ../dev/mini/proteomes.tar bounded.tsv 8` | 0.927242 | 0:00.22 | 56380 |
| simd | `env CEDAR_DUMP=simd.edges ./orthologs/run.sh ../dev/mini/proteomes.tar simd.tsv 8` | 1.000000 | 0:00.51 | 68948 |
| dense320 | `env CEDAR_SEEDS=320 CEDAR_DUMP=dense320.edges ./orthologs/run.sh ../dev/mini/proteomes.tar dense320.tsv 8` | 1.000000 | 0:00.21 | 55988 |
| final8 | `./orthologs/run.sh ../dev/mini/proteomes.tar final8.tsv 8` | 1.000000 | 0:00.52 | 68920 |
| final1 | `./orthologs/run.sh ../dev/mini/proteomes.tar final1.tsv 1` | 1.000000 | 0:03.92 | 68940 |
| final_scalar8 | `env CEDAR_SIMD=0 ./orthologs/run.sh ../dev/mini/proteomes.tar final_scalar8.tsv 8` | 1.000000 | 0:00.69 | 68876 |
| final_bounded | `env CEDAR_SEEDS=320 CEDAR_TREE_LIMIT=16 CEDAR_REP_LIMIT=32 ./orthologs/run.sh ../dev/mini/proteomes.tar final_bounded.tsv 8` | 1.000000 | 0:00.21 | 56376 |
| final_guide | `env CEDAR_GUIDE_LIMIT=4 ./orthologs/run.sh ../dev/mini/proteomes.tar final_guide.tsv 8` | 1.000000 | 0:00.52 | 68908 |
| final_fallback | `env CEDAR_SEEDS=320 CEDAR_TREE_LIMIT=4 CEDAR_REP_LIMIT=6 ./orthologs/run.sh ../dev/mini/proteomes.tar final_fallback.tsv 8` | 1.000000 | 0:00.21 | 56176 |
| final_hot | `env CEDAR_MAX_POST=8 ./orthologs/run.sh ../dev/mini/proteomes.tar final_hot.tsv 8` | 1.000000 | 0:00.52 | 69032 |
| sampled_final | `env CEDAR_SEEDS=320 CEDAR_TREE_LIMIT=16 CEDAR_REP_LIMIT=32 ./orthologs/run.sh ../dev/mini/proteomes.tar sampled_final.tsv 8` | 1.000000 | 0:00.21 | 56576 |
| sampled_mixed | `env CEDAR_RATIO=0.5 CEDAR_TREE_LIMIT=16 CEDAR_REP_LIMIT=24 ./orthologs/run.sh ../dev/mini/proteomes.tar sampled_mixed.tsv 8` | 1.000000 | 0:00.52 | 69036 |

The final score/consistency commands were:

```sh
python - <<'PY'
import runpy, json
from pathlib import Path
score_run = runpy.run_path('../score.py')['score_run']
dev = Path('../dev/mini')
for stem in ['final8', 'final1', 'final_scalar8', 'final_bounded',
             'final_guide', 'final_fallback', 'final_hot']:
    result = score_run(dev, Path(stem + '.tsv'), dev, None)
    print(stem, json.dumps(result))
    Path(stem + '.score.json').write_text(json.dumps(result, indent=2))
PY
cmp final8.tsv final1.tsv
cmp final8.tsv final_scalar8.tsv
```

Work-directory diagnostic commands included `python analyze.py`, `python analyze.py seeded`, `python analyze.py validated320`, `python tune_graph.py`, `python tree_proto.py`, `python tree_proto.py seed5`, `python tree30.py seed1`, `python tree30.py wide`, `python tree30.py validated320`, and `python tree30.py capfull`. They examined development edge dumps and truth. Tree prototypes reached F1 0.991948 and 0.995185 before integration. Their end-to-end runtime was not measured because they reused completed search output.

Initial SIMD and sanitizer commands:

```sh
g++ -std=c++17 -O3 -fopenmp verify_align.cpp -o verify_align
./verify_align
g++ -O1 -g -std=c++17 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer orthologs/main.cpp -o cedar_sanitize
ASAN_OPTIONS=detect_leaks=1 ./cedar_sanitize ../dev/mini/proteomes.tar sanitized.tsv 4 >sanitized.stdout 2>sanitized.log
cmp sanitized.tsv formatted.tsv
```

`check_align.cpp` is the packaged, archive-argument version of that checker. Final clean-copy verification is recorded below.

### Clean-copy verification

The final source-only copy rebuilt successfully in 0:08.19. Its timed run took 0:00.52 with 68704 KiB peak RSS and again produced all 626 proteins in 100 exact families: weighted precision, recall and F1 1.000. The output matched the earlier default run byte-for-byte. Final scalar/AVX2 checking again passed all 1,152 comparisons. Sanitizer runs passed both the default partitioning path and forced representative assignment with deliberately relaxed core grouping.

Exact commands:

```sh
python - <<'PY'
import shutil
shutil.copytree('orthologs', 'fresh_check',
                ignore=shutil.ignore_patterns('cedar', '*.o'))
PY
/usr/bin/time -v ./fresh_check/build.sh > fresh_build.stdout 2> fresh_build.log
/usr/bin/time -v ./fresh_check/run.sh ../dev/mini/proteomes.tar fresh.tsv 8 > fresh.stdout 2> fresh.log
cmp fresh.tsv final8.tsv
g++ -std=c++17 -O3 -fopenmp orthologs/check_align.cpp -o check_align
./check_align ../dev/mini/proteomes.tar > check_align.log
g++ -O1 -g -std=c++17 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer orthologs/main.cpp -o cedar_sanitize_final
ASAN_OPTIONS=detect_leaks=1 ./cedar_sanitize_final ../dev/mini/proteomes.tar sanitized_final.tsv 4 >sanitized_final.stdout 2>sanitized_final.log
ASAN_OPTIONS=detect_leaks=1 CEDAR_RATIO=0.5 CEDAR_TREE_LIMIT=16 CEDAR_REP_LIMIT=24 ./cedar_sanitize_final ../dev/mini/proteomes.tar sanitized_sampled.tsv 4 >sanitized_sampled.stdout 2>sanitized_sampled.log
cmp sanitized_final.tsv fresh.tsv
cmp sanitized_sampled.tsv sampled_mixed.tsv
python - <<'PY'
import runpy, json
from pathlib import Path
score_run = runpy.run_path('../score.py')['score_run']
dev = Path('../dev/mini')
result = score_run(dev, Path('fresh.tsv'), dev, None)
print(json.dumps(result, indent=2))
Path('fresh.score.json').write_text(json.dumps(result, indent=2))
PY
```

The same supplied FASTA contents were also reserialized with long opaque filenames and CRLF line endings, using both PAX and GNU tar formats. Both outputs were byte-identical to the ordinary mini output. This checked archive/header handling without introducing new sequence data; these runs were not separately timed with the external timer.

```sh
python - <<'PY'
import tarfile, io
with tarfile.open('../dev/mini/proteomes.tar', 'r:') as source:
    records = [(m.name, source.extractfile(m).read())
               for m in source if m.isfile()]
for style, fmt in [('pax', tarfile.PAX_FORMAT), ('gnu', tarfile.GNU_FORMAT)]:
    with tarfile.open('repacked_' + style + '.tar', 'w', format=fmt) as dest:
        for i, (name, data) in enumerate(records):
            body = data.replace(b'\n', b'\r\n')
            member = tarfile.TarInfo('genome_' + str(i) + '_' + 'x'*120 + '.faa')
            member.size = len(body)
            dest.addfile(member, io.BytesIO(body))
PY
./fresh_check/run.sh repacked_pax.tar repacked_pax.tsv 8 >repacked_pax.stdout 2>repacked_pax.log
./fresh_check/run.sh repacked_gnu.tar repacked_gnu.tsv 8 >repacked_gnu.stdout 2>repacked_gnu.log
cmp fresh.tsv repacked_pax.tsv
cmp fresh.tsv repacked_gnu.tsv
```


## Limits

Accuracy, wall time and peak RAM on full proteomes, hundreds of real genomes or hidden sets were not measured: only the mini panel was supplied. Comparisons against the named established tools were not measured because those programs are unavailable and prohibited here. No claim of beating them is made. GPU behavior was not measured or supported; no GPU was allocated.

Finite seed, candidate and posting budgets can miss remote homology or split large families. Composition adjustment is heuristic. A band can omit a better alignment across a large indel or rearrangement. Partial-domain matches can still connect unrelated proteins, and conservative attachment can leave genuine fragments separate. Scores and negative-log distances are not calibrated substitution distances or E-values.

The distance-based guide can be wrong under rate variation, sparse homology or horizontal transfer. Loss, missing outgroups and incomplete annotations can make duplication timing unidentifiable. Using the guide ancestor of represented genomes may split a younger duplication when informative outgroup copies are absent. Requiring witnesses across guide sides may retain an ancient duplication after witness loss. Neighbor-joining, representative sampling and graph fallback are approximations; fallback can split divergent in-paralogs or retain similar out-paralogs.

Seed postings use 32-bit offsets and reject more than 4,294,967,295 occurrences. Protein counts and sequence positions must fit signed 32-bit integers. Memory still grows with input, retained seeds, candidates, edges and thread scratch. Bounded trees do not guarantee any input fits any RAM limit. Very long or unusually repetitive/expanded proteomes may remain expensive. Large-scale memory and the four-hour limit were not empirically validated on unavailable data.
