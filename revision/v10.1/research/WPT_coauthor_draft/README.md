# The Optimization Landscape of Rectenna-Aware Multisine Wireless Power Transfer

First coauthor draft. Open **WPT_landscape_draft1.pdf** for the 12-page manuscript. The authors and their order follow the submitted TCOM version. The draft uses black and white with grayscale figures in a two-column article layout. The title and author list are for discussion. Publisher formatting, affiliations, funding and submission metadata await the final version.

## Reading the paper

- Pages 1–2 introduce the choice on simulated link 15 and the difference between RF input, peak voltage and predicted DC.
- Pages 3–5 explain which solutions can coexist. Figure 3 contrasts a jump in allocation with a vanishing DC difference at the tie.
- Pages 5–6 establish when further iteration cannot help. Algorithm 1 describes the recovery procedure. The seven-path example limits it.
- Pages 6–8 present three kinds of evidence. Table II concerns global guarantees, Table III compares feasible candidates, and Figure 6 shows how the interpretation changes with tolerance.
- Pages 8–9 identify what the VNA measured and what remains to be tested. The circuit protocol is a proposal.
- Pages 10–12 give the proofs, computational details and references.

## Editing

**main.tex** is the editable entry point. Text lives in **sections/**, and the eight diagrams and plots are native TikZ source in **figures/**. Compile from this folder with Tectonic or run XeLaTeX twice. All figures are embedded as vector instructions. The data tables in **data/** are provided for review and are unnecessary for compilation. Editing the tables does not redraw the figures automatically.

The separate single-file edition **WPT_landscape_draft1.tex** contains the same manuscript and TikZ source. It can be used alone. Choose one editing route and keep that copy authoritative. The single-file and modular builds have the same 12 pages and text, with a minor difference in spacing on page 6. The distributed PDF comes from the single-file edition.

The review build used Tectonic 0.17 and local Windows Times New Roman fonts. The source can also use an installed Times New Roman or TeX Gyre Termes via fontspec. When needed for an offline Windows build, copy times.ttf, timesi.ttf, timesbd.ttf and timesbi.ttf from the local Windows Fonts directory into the build folder for personal use. No font files are distributed. A different font or LaTeX release may change pagination. The conditional column break at the start of sections/references.tex balances the last page and can be removed after edits.

## Review status

Search for **Pending validation** in the PDF. The open comparisons, VNA assumptions and circuit check are identified separately. EVIDENCE.md maps the results to the earlier studies and identifies the checks needed before submission. No new optimization campaign or circuit experiment was conducted for this draft.
