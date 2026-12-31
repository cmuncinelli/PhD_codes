# Closure tests of the post-processing

After a change that should not alter any result (a cleanup, a file split in two, a folder that moved), are the plots, the numbers and the logs still the same? `run_closure.sh` answers that. It runs two versions of `RingPol_RAW_LocalHelpers/` on the same inputs, and compares everything they write.

The outputs of the O2 consumer have a closure test of their own, [`O2PhysicsTools/compareConsumerOutputs.cxx`](../../O2PhysicsTools/compareConsumerOutputs.cxx): it compares two `ConsumerResults_*.root` files, made by two versions of the O2Physics code.

| File | What it is |
|---|---|
| `run_closure.sh` | The test. `--help` has every option |
| `makeSyntheticConsumer.cxx` | Writes files that look like the output of the consumer, filled with random numbers |
| `consumer_layout.txt` | What those files hold: every histogram of the consumer and its axes |
| `comparePostProcessing.cxx` | Compares two sets of output files, object by object |

## How to use it

Load the O2 environment first. While changing the code:

```bash
./run_closure.sh --quick
```

This compares the checkout as it is, with its uncommitted changes, to `master`. To compare with another commit, branch or tag, give its name at the end. Before merging, run the full test, and then a real wagon, by its train ID:

```bash
./run_closure.sh
./run_closure.sh --real 839031
```

> The final closure test would be to run something such as `./run_closure.sh --real 839031 33db175`. This compares to commit 33db175, which came before we did any change to the summary plots, right after introducing the closure-test macros (8e03530 is not old enough: it already has the first of the two optimizations). It recompiles the summaryPlots macro against that previous version, and our latest, then gives the closure output. Ultimate full check of all steps (using the framework that we laid out instead of having to manually generate a auxiliarySummaryPlots.root backup and new version) would be:
```bash
# First two checks are cheap and should ALWAYS be "CLOSED", as they just compare a commit with itself (any discrepancy would be a random effect, which should not be the case for post-processing, which is deterministic):
cd <whateverPathYouPlacedTheRepo>; git pull; cd RingPol_RAW_LocalHelpers/closure; ./run_closure.sh --real 839031 33db175; ./run_closure.sh --self --quick; ./run_closure.sh --self --real 839031
# Then clean up with:
./run_closure.sh --clean
```

On 4 cores, the quick test takes about 3 minutes and the full one about 12, most of it compiling and extracting signals. The outputs of the old version are kept, so the next tests against the same commit only run the new one. Everything goes to `/home/users/cicerodm/RingPol/closure` (`--work-dir` changes it). The real wagons are only read.

While they run, the terminal shows every step of the new version, and the main ones of the old version. The last line is `CLOSED` or `NOT CLOSED`. If it is not closed, the differences are in three files of the `runs/after_<date>` folder: `plots.txt`, `steps.diff` and `logs.diff`.

The report ends with the paths of the summary plots of both versions, to open them side by side, and is saved as `closure.txt` in the same folder. It also has the time that each version took, and says which programs differ between the two. Those programs are in `bin/before/` and `bin/after/` of the work folder.

## Two files of your own

To compare two files that already exist, e.g. a backup, no test has to run. The tool that compares the plots takes any two `.root` files, or two folders (it is compiled by the first `run_closure.sh`):

```bash
/home/users/cicerodm/RingPol/closure/bin/comparePostProcessing.exe backup.root auxiliarySummaryPlots.root --report differences.txt
```

`run_closure.sh` is the better test of a change in the code, since everything else is the same on both sides. An old file may also differ because its inputs, its reference wagons or its compiler flags were others.

## When a difference is intended

Something that moved to another folder or file, that was removed, or that is new, goes in a map, one line each:

```
*/results_consumer/auxiliarySummaryPlots.root:EQD/   */results_consumer/story.root:EQD/   # Moved
*/results_consumer/auxiliarySummaryPlots.root:Old/   -                                    # Removed
-   */results_consumer/auxiliarySummaryPlots.root:Extra/                                  # New
```

An address is written as the test prints it, `PP/Synthetic/results_consumer/...`, or with `*/` for every wagon. One that ends in `/` or `:` stands for everything below it. Then:

```bash
./run_closure.sh --map my_changes.txt
```

If the order of a sum changed, its last digits may change too. `--tolerance 1e-12` accepts that, and the test still says how large the largest difference was.

## What "the same" means

- **Plots and histograms**: the same bytes in the file. This is stricter than comparing by eye or bin by bin: a colour, a title or the last bit of an error bar counts. When the bytes differ, the tool looks for the reason. It only calls it "same drawing" if that is something no plot shows (the internal name of a histogram inside a canvas, or the list of colours that ROOT stores with some canvases). Anything it cannot explain is `DIFFERENT`.
- **Logs**: the same lines, without folder names and durations.
- **Steps**: the same steps ended in `OK`, `FAILED` or `SKIPPED`.

The macros have nothing random in them (the replicas of the template have a fixed seed), so no tolerance is needed. `--self` checks it: it runs this checkout twice.

Both versions are compiled with `-O2 -ffp-contract=off`, not with the flags of a normal run. With `-march=native`, the compiler merges some products and sums into one instruction that rounds differently, and which ones depends on the code around them: moving a function to another file could change the last digit of a result.

## The synthetic files

They have the shapes that the macros look for: a mass peak, a sine in phi, positive denominators. They have no physics in them, and each histogram is filled on its own, so the checks of one histogram against another complain in the logs. That is expected, and the same in both versions.

They run most of the code, but not all of it. Lines of each macro that run in the full test (measured on 2026-12-30):

| Macro | Lines |
|---|---|
| `auxiliarySummaryPlots.cxx` | 90% (also in the quick test) |
| `zvtxBitForensics.cxx`, `makeCumulativeDCAdauProfile.cxx` | 92% |
| `extractDeltaErrors.cxx` | 83% |
| `signalExtractionRing.cxx` | 79% |
| `auxiliaryPerConfigPlots.cxx` | 74% |

What the summary does not draw from them:

- `PerV0Subtraction/`, the $K^0_S$ comparison and the efficiency in bins of $\eta$, which need histograms that agree with each other
- the wagons that refine the template's bins (`_templateAbsPhi36`, `_templateZVtx4`), which need other axes
- the toy model, which has no synthetic file, and the one-to-one comparisons, which are off by default
- whatever only happens with real data, as an empty bin or a fit that fails in some corner

They say nothing about speed either: they are almost empty, and what is slow on them is not what is slow on real data. For that, read the log of a real summary (`auxSummaryPlots.log`), where each block starts with the time so far.

This is why the last test before merging is one with `--real`.

When the consumer books something new, or changes an axis, write the layout again from new files. The first one gives what every configuration has, and the others what only they have:

```bash
cd /home/users/cicerodm/RingPol/LHC25ae_pass2/ITSandTPC/results_consumer
/home/users/cicerodm/RingPol/closure/bin/makeSyntheticConsumer.exe --describe /home/users/cicerodm/PhD_codes/RingPol_RAW_LocalHelpers/closure/consumer_layout.txt \
  ConsumerResults_JustLambda.root useRingZ=ConsumerResults_JustLambda_useRingZ.root analysisCuts=ConsumerResults_JustLambda_analysisCuts.root
```
