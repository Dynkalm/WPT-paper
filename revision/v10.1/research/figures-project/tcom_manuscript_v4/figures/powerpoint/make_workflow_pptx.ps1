# Creates an authentic IEEE single-column (3.50 x 1.85 in) Paper Overview Workflow Flowchart
# natively in Microsoft PowerPoint (inspired by ver 3 Fig. 1's clean 2-row S-flow layout)
# and exports vector PDF (figures\fig_workflow.pdf) + 300-DPI PNG (figures\fig_workflow.png).
# Requires BypassSandbox: true for Office16 PowerPoint COM automation.

$ErrorActionPreference = "Stop"

$FigDir  = "C:\Users\happy\.gemini\antigravity\scratch\wpt-report3-readable\tcom_manuscript_v4\figures"
$PptDir  = Join-Path $FigDir "powerpoint"
New-Item -ItemType Directory -Force -Path $PptDir | Out-Null

$PptxPath = Join-Path $PptDir "fig_workflow.pptx"
$PdfPath  = Join-Path $FigDir "fig_workflow.pdf"
$PngPath  = Join-Path $FigDir "fig_workflow.png"

function RGB([int]$r, [int]$g, [int]$b) {
    return ($r + ($g * 256) + ($b * 65536))
}

# Authentic human IEEE PowerPoint palette (inspired by ver 3 Fig. 1 — sharp flat blocks, zero AI pastels)
$C_WHITE    = RGB 255 255 255
$C_BLACK    = RGB 20  20  20
$C_CHARCOAL = RGB 74  78  84     # Box 1: Physical Formulation (Sec. II)
$C_BLUE     = RGB 0   114 189    # Box 2 & Box 6: Classic IEEE/MATLAB blue
$C_CRIMSON  = RGB 162 20  47     # Box 3: Intermediate Competition (Sec. IV)
$C_SLATE    = RGB 68  95  122    # Box 4: Multi-Solver & 0.1 dB Sweeps (Sec. V)
$C_LTGRAY   = RGB 233 237 242    # Box 5: Concentrated Recovery (Sec. VI-A)
$C_DARKTXT  = RGB 30  35  42
$C_BORDER   = RGB 110 120 132

$msoFalse = 0
$msoTrue  = -1
$msoShapeRectangle = 1
$msoEditingAuto = 0
$msoSegmentLine = 0
$ppAlignCenter = 2
$msoAnchorMiddle = 3
$ppAutoSizeNone = 0

$ppt = $null
$pres = $null
try {
    $ppt = New-Object -ComObject PowerPoint.Application
    $pres = $ppt.Presentations.Add($msoFalse)

    # Exact IEEE single-column slide size: 3.50 x 1.85 in (252.0 x 133.2 pt)
    $pres.PageSetup.SlideWidth  = 252.0
    $pres.PageSetup.SlideHeight = 133.2

    $slide = $pres.Slides.Add(1, 12) # ppLayoutBlank
    $slide.FollowMasterBackground = $msoFalse
    $slide.Background.Fill.Solid()
    $slide.Background.Fill.ForeColor.RGB = $C_WHITE

    function Add-FlowBox {
        param(
            [double]$L, [double]$T, [double]$W, [double]$H,
            [int]$FillCol, [int]$BorderCol, [double]$BorderWt,
            [string]$Title, [string]$SecTag, [string]$Line1, [string]$Line2,
            [int]$TitleCol = $C_WHITE, [int]$BodyCol = $C_WHITE, [int]$SecCol = $C_WHITE
        )
        $box = $slide.Shapes.AddShape($msoShapeRectangle, $L, $T, $W, $H)
        $box.Fill.Visible = $msoTrue
        $box.Fill.Solid()
        $box.Fill.ForeColor.RGB = $FillCol
        if ($BorderWt -gt 0) {
            $box.Line.Visible = $msoTrue
            $box.Line.ForeColor.RGB = $BorderCol
            $box.Line.Weight = $BorderWt
        } else {
            $box.Line.Visible = $msoFalse
        }
        $box.Shadow.Visible = $msoFalse

        $tf = $box.TextFrame
        $tf.AutoSize       = $ppAutoSizeNone
        $tf.MarginLeft     = 2.5
        $tf.MarginRight    = 2.5
        $tf.MarginTop      = 2.5
        $tf.MarginBottom   = 2.5
        $tf.WordWrap       = $msoTrue
        $tf.VerticalAnchor = $msoAnchorMiddle

        $tr = $tf.TextRange
        $tr.Text = "$Title`r$SecTag`r$Line1`r$Line2"

        # Base styling applied to ALL paragraphs first (prevents default 18 pt fallback!)
        $tr.Font.Name = "Arial"
        $tr.Font.Size = 5.9
        $tr.Font.Bold = $msoFalse
        $tr.Font.Italic = $msoFalse
        $tr.Font.Color.RGB = $BodyCol
        $tr.ParagraphFormat.Alignment = $ppAlignCenter
        $tr.ParagraphFormat.LineRuleWithin = $msoTrue
        $tr.ParagraphFormat.SpaceWithin = 1.05
        $tr.ParagraphFormat.SpaceAfter = 0.0
        $tr.ParagraphFormat.SpaceBefore = 0.0

        # Paragraph 1: Title (bold 6.7 pt)
        $p1 = $tr.Paragraphs(1)
        $p1.Font.Size = 6.7
        $p1.Font.Bold = $msoTrue
        $p1.Font.Color.RGB = $TitleCol
        $p1.ParagraphFormat.SpaceAfter = 1.0

        # Paragraph 2: Section tag (italic 5.8 pt)
        $p2 = $tr.Paragraphs(2)
        $p2.Font.Size = 5.8
        $p2.Font.Italic = $msoTrue
        $p2.Font.Color.RGB = $SecCol
        $p2.ParagraphFormat.SpaceAfter = 2.5

        return $box
    }

    function Add-TriArrow {
        param([double]$CX, [double]$CY, [string]$Dir, [double]$Size = 3.8, [int]$Col = $C_BLACK)
        $s = $Size
        switch ($Dir) {
            "R" {
                $fb = $slide.Shapes.BuildFreeform($msoEditingAuto, [single]($CX - $s*0.85), [single]($CY - $s))
                $fb.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($CX + $s*0.95), [single]$CY)
                $fb.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($CX - $s*0.85), [single]($CY + $s))
                $fb.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($CX - $s*0.85), [single]($CY - $s))
            }
            "L" {
                $fb = $slide.Shapes.BuildFreeform($msoEditingAuto, [single]($CX + $s*0.85), [single]($CY - $s))
                $fb.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($CX - $s*0.95), [single]$CY)
                $fb.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($CX + $s*0.85), [single]($CY + $s))
                $fb.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($CX + $s*0.85), [single]($CY - $s))
            }
            "D" {
                $fb = $slide.Shapes.BuildFreeform($msoEditingAuto, [single]($CX - $s), [single]($CY - $s*0.80))
                $fb.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($CX + $s), [single]($CY - $s*0.80))
                $fb.AddNodes($msoSegmentLine, $msoEditingAuto, [single]$CX, [single]($CY + $s*0.95))
                $fb.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($CX - $s), [single]($CY - $s*0.80))
            }
        }
        $shp = $fb.ConvertToShape()
        $shp.Fill.Visible = $msoTrue
        $shp.Fill.Solid()
        $shp.Fill.ForeColor.RGB = $Col
        $shp.Line.Visible = $msoFalse
        $shp.Shadow.Visible = $msoFalse
        return $shp
    }

    # Layout grid: 3 columns x 2 rows S-flow inside 252.0 x 133.2 pt
    $bw = 74.0; $bh = 55.0
    $x1 = 4.0;  $x2 = 89.0;  $x3 = 174.0
    $y1 = 5.0;  $y2 = 73.0
    $min = [char]0x2212

    # ROW 1 (L -> R): Boxes 1 -> 2 -> 3
    $b1 = Add-FlowBox -L $x1 -T $y1 -W $bw -H $bh -FillCol $C_CHARCOAL -BorderCol $C_CHARCOAL -BorderWt 0 `
        -Title "1. Physical Formulation" -SecTag "(Section II)" `
        -Line1 "max log Fx(u), ${min}20..0 dBm" -Line2 "RF ceiling pmax & KKT" `
        -SecCol (RGB 215 220 226)

    $b2 = Add-FlowBox -L $x2 -T $y1 -W $bw -H $bh -FillCol $C_BLUE -BorderCol $C_BLUE -BorderWt 0 `
        -Title "2. Certified Regimes" -SecTag "(Section III)" `
        -Line1 "Weak: 1-tone (Prop. 1)" -Line2 "High: unique (Prop. 2)" `
        -SecCol (RGB 215 235 250)

    $b3 = Add-FlowBox -L $x3 -T $y1 -W $bw -H $bh -FillCol $C_CRIMSON -BorderCol $C_CRIMSON -BorderWt 0 `
        -Title "3. Intermediate Competition" -SecTag "(Section IV)" `
        -Line1 "Frequency mixing (J4)" -Line2 "Fold jump & MT reversal" `
        -SecCol (RGB 248 215 220)

    # ROW 2 (R -> L, flowing down from Box 3): Boxes 4 -> 5 -> 6
    $b4 = Add-FlowBox -L $x3 -T $y2 -W $bw -H $bh -FillCol $C_SLATE -BorderCol $C_SLATE -BorderWt 0 `
        -Title "4. Multi-Solver Sweeps" -SecTag "(Section V)" `
        -Line1 "76-case pilot & 96 links" -Line2 "0.1 dB grid & 36 VNA" `
        -SecCol (RGB 215 225 236)

    $b5 = Add-FlowBox -L $x2 -T $y2 -W $bw -H $bh -FillCol $C_LTGRAY -BorderCol $C_BORDER -BorderWt 0.75 `
        -Title "5. Concentrated Recovery" -SecTag "(Section VI-A)" `
        -Line1 "1-tone + pair (0 misses)" -Line2 "& 7-path spacing limit" `
        -TitleCol $C_DARKTXT -BodyCol $C_DARKTXT -SecCol (RGB 85 95 108)

    $b6 = Add-FlowBox -L $x1 -T $y2 -W $bw -H $bh -FillCol $C_BLUE -BorderCol $C_BLUE -BorderWt 0 `
        -Title "6. Global Certification" -SecTag "(Sections VI-B & VI-C)" `
        -Line1 "Finite DC bounds (65/74)" -Line2 "& transmitter workflow" `
        -SecCol (RGB 215 235 250)

    # Crisp S-flow solid triangle arrows
    Add-TriArrow -CX 83.5  -CY ($y1 + $bh/2.0) -Dir "R" -Size 3.8 | Out-Null
    Add-TriArrow -CX 168.5 -CY ($y1 + $bh/2.0) -Dir "R" -Size 3.8 | Out-Null
    Add-TriArrow -CX ($x3 + $bw/2.0) -CY 66.5  -Dir "D" -Size 3.8 | Out-Null
    Add-TriArrow -CX 168.5 -CY ($y2 + $bh/2.0) -Dir "L" -Size 3.8 | Out-Null
    Add-TriArrow -CX 83.5  -CY ($y2 + $bh/2.0) -Dir "L" -Size 3.8 | Out-Null

    # Format math subscripts cleanly in Box 1 and Box 3
    $t1 = $b1.TextFrame.TextRange
    $idxFx = $t1.Text.IndexOf("Fx(u)")
    if ($idxFx -ge 0) {
        $t1.Characters($idxFx + 1, 1).Font.Italic = $msoTrue
        $t1.Characters($idxFx + 2, 1).Font.Italic = $msoTrue
        $t1.Characters($idxFx + 2, 1).Font.Subscript = $msoTrue
        $t1.Characters($idxFx + 2, 1).Font.BaselineOffset = -0.25
        $t1.Characters($idxFx + 4, 1).Font.Italic = $msoTrue
    }
    $idxPm = $t1.Text.IndexOf("pmax")
    if ($idxPm -ge 0) {
        $t1.Characters($idxPm + 1, 1).Font.Italic = $msoTrue
        $t1.Characters($idxPm + 2, 3).Font.Subscript = $msoTrue
        $t1.Characters($idxPm + 2, 3).Font.BaselineOffset = -0.25
    }
    $t3 = $b3.TextFrame.TextRange
    $idxJ4 = $t3.Text.IndexOf("J4")
    if ($idxJ4 -ge 0) {
        $t3.Characters($idxJ4 + 1, 1).Font.Italic = $msoTrue
        $t3.Characters($idxJ4 + 2, 1).Font.Subscript = $msoTrue
        $t3.Characters($idxJ4 + 2, 1).Font.BaselineOffset = -0.25
    }

    $pres.SaveAs($PptxPath)
    $pres.SaveAs($PdfPath, 32)
    $slide.Export($PngPath, "PNG", 1050, 555)

    Write-Host "SUCCESS: Saved $PptxPath"
    Write-Host "SUCCESS: Exported vector $PdfPath"
    Write-Host "SUCCESS: Exported 300-DPI $PngPath (1050 x 555 px)"
}
finally {
    if ($pres -ne $null) { try { $pres.Close() } catch {} }
    if ($ppt -ne $null)  { try { $ppt.Quit() }  catch {} }
    [System.GC]::Collect()
    [System.GC]::WaitForPendingFinalizers()
}
