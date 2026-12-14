# Reading and rebuilding the report

Start with [the PDF](reconstruction.pdf). The opening page states the decision. Sections 1–4 explain why it changes the claims, Sections 5–7 test the numerical evidence, Section 8 is a manuscript editing map, and Section 9 lists the remaining evidence. Equation and figure numbers in the map belong to the submitted paper.

| Source | Editorial responsibility |
|---|---|
| [reconstruction.tex](reconstruction.tex) | Model, theorem reconstruction, continuous obstruction, stability threshold and global sufficient bounds |
| [pilot.tex](pilot.tex) | Numerical method, acceptance criteria, failures, figures and paired interpretation |
| [migration.tex](migration.tex) | Manuscript crosswalk and code transition plan |
| [handoff.tex](handoff.tex) | Independent validation, estimated serial cost, contingencies and laboratory requests |
| [generated](generated/) | Machine-derived numbers and vector figures. Regenerate from the CSVs before updating the narrative. |

From this directory run `tectonic reconstruction.tex`. Tectonic 0.17.0 compiles the supplied tables and plots directly. A clean installation may fetch TeX packages and fonts. To change the evidence, first follow the [pilot guide](../README.md). Rebuild the generated folder with MATLAB and recheck every sentence quoting numbers, including runtime, support, stability and exceptions. Review the final PDF page by page, especially line wraps in the manuscript map.

The title and manuscript crosswalk refer to the actual submitted version. The underlying submission and correspondence stay outside this folder. The repository keeps the archived drafts as separate research provenance.
