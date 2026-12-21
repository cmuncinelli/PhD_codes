# What is in this folder?
A collection of files to help you out when preparing for a PR in O2Physics! It is a real good practice to properly clean your files and review the changes before doing a Pull Request (PR) in the main repository! :D
> I myself still rely on some checks from the CI, but it is best to anticipate as many of them as possible.
- [`tasksForCI_indotVScode.json`](tasksForCI_indotVScode.json) configures linting, formatting and clang-tidy tasks straight from VS Code. Copy it to `.vscode/tasks.json` at the root of your workspace -- VS Code only reads tasks from a file with exactly that name. You can call this via `Ctrl + Shift + P` --> `Tasks: Run Task`. Inside that you will find the tasks described in this `tasks.json` file, which are summarized below:
    - `O2: Format and Lint` (default build task, `Ctrl + Shift + B`): runs `Scripts/format_includes.py` and then clang-format, in the same order as CI (the include fix must run before clang-format sorts the includes), followed by the O2 linter.
    - `O2: Pre-PR Check`: the same plus clang-tidy, with the repository's `.clang-tidy`. It takes a minute or more per file, so it is kept out of the default task. It needs a fresh build, since `-p .` reads the `compile_commands.json` that aliBuild symlinks into the source tree.
    - `O2: Clear Linter Squiggles`: clears the markers of both the O2 linter and clang-tidy.
    - clang-format and clang-tidy come from alidist's Clang, loaded with `Clang/latest` because Clang is only a build dependency of O2Physics. CI's formatter can lag behind alidist's Clang version; if it disagrees, the CI bot opens a PR with its fixes on your branch.

- [`extensivePrePRTools.txt`](extensivePrePRTools.txt) is a checklist of terminal commands to run by hand before opening a PR, complementing the per-file VS Code tasks above. The commands are adapted from the [ALICE O2 Tools README](https://github.com/AliceO2Group/analysis-framework/blob/master/docs/tools/README.md) (rendered at [aliceo2group.github.io](https://aliceo2group.github.io/analysis-framework/docs/tools/)). The idea is to reproduce locally the CI checks that `tasks.json` does not cover, so that the PR goes through CI without surprises:
    - The include cleaner: clang-tidy restricted to `misc-include-cleaner`, `google-global-names-in-headers` and `misc-unused-using-decls`, with `-fix` to apply the include changes automatically. It runs first, as it adds and removes includes that the formatting step then sorts. `O2: Pre-PR Check` is run on each file afterwards.
    - Include formatting and clang-format over all the analysis files in one go (the same as the `O2: Format Current File` task).
    - cppcheck in file mode and cpplint, both run by MegaLinter on GitHub with configuration files tracked in the O2Physics root (`cppcheck_suppressions` and `CPPLINT.cfg`), so they must be run from there.
    - The analysis files are listed once, in the `FILES` variable at the top, and each check writes its results to a log file in `~`. The end of the file also shows how to turn the cppcheck results into a browsable HTML report.

---

# Suggested order before a PR -- tools that modify files come first, then the ones that only report:
1. Include cleaner, from [`extensivePrePRTools.txt`](extensivePrePRTools.txt).
2. Build, as `-fix` may remove an include that is still needed, and the build also refreshes `compile_commands.json` for clang-tidy.
3. `O2: Pre-PR Check` on each analysis file (formatting, O2 linter and clang-tidy).
4. cppcheck and cpplint, from [`extensivePrePRTools.txt`](extensivePrePRTools.txt).
5. After fixing what was reported, run `O2: Format and Lint` again on the edited files, re-run the checks that had findings, and do a final build.