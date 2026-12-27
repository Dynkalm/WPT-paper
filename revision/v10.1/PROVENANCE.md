# Where the files came from

The code index hashes the committed Git files. A Windows checkout may convert LF to CRLF for older scripts outside this snapshot. Compare those files with the Git archive when checking exact bytes.

This release keeps the submitted-era baseline, first physical reconstruction and December manuscript distinct. `2dd5b85` is the earlier main branch. `a73ea6a` is the physical pilot from PR #4. `2c96dd5` imports the supplied paper, artwork and numerical records. `c381d9d` adds the recovered research files. All hashes below are SHA-256. The exact input ZIPs are in the private local handoff.

| Supplied item | Repository location | SHA-256 of original |
|---|---|---|
| `군대직전tcom.zip` | Preserved in local handoff | `a4ff2449a38c634e84ce1830751a0738c1a4d1a738917bc91eb7180aa4e64d04` |
| `1227ver10_1.zip` | [13 files, extracted](paper/source/) | `d3c7678fdd5aa3642558cc29ef9dfee1faf2bf9d3db58af914796098355ca593` |
| `1227ver9_3_Supplement.zip` | [51 files, extracted](supplement/) | `8f38b0437669beed5bf18f0d970603e84a0cb7475933fe2fa01bcc83e4254676` |
| Clean paper | [PDF](paper/1227ver10_1.pdf) | `52c9b7ebeaa476737e0852d297e5fe1c405c4531b60c86d1d63e47ff8f0e9cec` |
| Marked paper | [PDF](paper/1227ver10_1_marked.pdf) | `3c96b98c1d348bb29ee8492d2c5dcc95777201ec362f3c9aa2228f8b4d4af850` |

* The supplied `paper/source/README.txt` discusses an earlier rewrite. The version designation comes from the supplied filenames and comparison of `main.tex` with the v10.1 Overleaf copy. The paper PDFs were not replaced by test builds.
* The archived numerical directory from the earlier revision discussion and the supplied 51 files match byte for byte. [Pretests](research/sensitivity-pretests/) retain the earlier probes and saved array. [Reproduction](REPRODUCTION.md) identifies the definitive programs.
* [Research output](research/output/) retains scientific scripts, data, checkpoints, text and reports from the project workspace, including earlier versions used for independent audits. [Earlier studies](research/early/) add laboratory workflow variants and tools extracted from older paper bundles. They are historical context, not additional independent trials.
* [Figure project](research/figures-project/) includes the recovered v4 development tree. The final author-provided manuscript PDF assets take precedence. The [figure guide](artwork/README.md) explains the mapping.
* [inventory.csv](inventory.csv) lists the source paths, file sizes and hashes of the imported manuscript, supplement, artwork and research snapshot. [code-index.csv](code-index.csv) indexes source files across the whole repository, including prior versions and new verification helpers. The inventory excludes its own file and new navigation and verification files. The local handoff has a separate checksum list for the complete snapshot, including the guides.
* Private correspondence, original reviewer files, previous submission packages and old Windows executables are local-only. No local credentials, installed applications, compiler caches or system fonts are part of this release. Some historical code embeds machine-specific paths. Inspect those paths and work in copies.
