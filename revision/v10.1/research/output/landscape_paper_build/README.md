# The Optimization Landscape of Rectenna-Aware Multisine Wireless Power Transfer

Read **WPT_optimization_landscape.pdf** for the complete black-and-white coauthor manuscript. Pages 1–9 present the research argument. The six appendices and references appear on pages 10–13. **WPT_appendix_decisions.md** explains the selection and placement of the material. The earlier briefing and its separate verification archive remain unchanged.

## Editing

The full text, equations, tables and eight vector figures are in **WPT_optimization_landscape.tex**. No external images are required. Run XeLaTeX twice, or compile with Tectonic. The text uses Times New Roman when available, with TeX Gyre Termes as a fallback. Changes of font can change line breaks.

The file uses the standard article class and a custom two-column composition designed for reading and printing. It is a discussion manuscript. A future journal submission will need the publisher's class, final authorship, bibliography and supporting materials.

Search for the numbered page comments or the sheet command. Each columns command has two arguments, left then right. All pages are composed individually to keep figures with their discussion. After changing the length of the text, compare each SHEET height to the TARGET in the build log and check the page count. Equation numbers are automatic. In-text references, figure labels and table numbers are set explicitly. Keep those references synchronized if moving material.

## Reproduce the Windows layout

The PDF used Tectonic and four Times New Roman files from Windows. The font files are not part of the archive. With a local Windows installation and Tectonic, run the following in PowerShell in a working copy.

    $target = Join-Path (Get-Location) 'local-build'
    New-Item -ItemType Directory -Path $target -Force | Out-Null
    Copy-Item -LiteralPath .\WPT_optimization_landscape.tex -Destination $target
    foreach ($font in 'times.ttf','timesi.ttf','timesbd.ttf','timesbi.ttf') {
        Copy-Item -LiteralPath (Join-Path "$env:WINDIR\Fonts" $font) -Destination $target
    }
    Push-Location $target
    try {
        tectonic --keep-logs WPT_optimization_landscape.tex
    } finally {
        Pop-Location
    }

The paper and editorial note can be read on their own. The original verification archive contains the numerical checks. Its page numbers refer to the previous 21-page briefing, whose layout differs from this paper.
