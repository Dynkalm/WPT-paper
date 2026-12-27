# Creates an authentic, editable Microsoft PowerPoint Fig. 1 (IEEE single-column 3.50 x 1.85 in)
# and exports vector PDF (figures\fig1_system_model.pdf) + 300-DPI PNG (figures\fig1_system_model.png).
# Requires BypassSandbox: true for Office16 PowerPoint COM automation.

$ErrorActionPreference = "Stop"

$FigDir  = "C:\Users\happy\.gemini\antigravity\scratch\wpt-report3-readable\tcom_manuscript_v4\figures"
$PptDir  = Join-Path $FigDir "powerpoint"
New-Item -ItemType Directory -Force -Path $PptDir | Out-Null

$PptxPath = Join-Path $PptDir "fig1_system_model.pptx"
$PdfPath  = Join-Path $FigDir "fig1_system_model.pdf"
$PngPath  = Join-Path $FigDir "fig1_system_model.png"

# Helper: PowerPoint BGR color integer from (R, G, B)
function RGB([int]$r, [int]$g, [int]$b) {
    return ($r + ($g * 256) + ($b * 65536))
}

$C_BLACK  = RGB 0 0 0
$C_DARK   = RGB 35 35 35
$C_GRAY   = RGB 105 105 105
$C_LIGHT  = RGB 248 249 250
$C_WHITE  = RGB 255 255 255
$C_BLUE   = RGB 0 114 189      # Classic MATLAB/IEEE blue #0072BD
$C_ORANGE = RGB 217 83 25      # Classic MATLAB orange #D95319

# PowerPoint COM enums
$msoFalse = 0
$msoTrue  = -1
$msoShapeRectangle = 1
$msoShapeOval = 9
$msoShapeIsoscelesTriangle = 7
$msoTextOrientationHorizontal = 1
$msoArrowheadTriangle = 2
$msoArrowheadOpen = 3
$msoArrowheadNone = 1
$msoLineDash = 4
$msoLineRoundDot = 3
$ppAlignLeft = 1
$ppAlignCenter = 2
$ppAlignRight = 3
$msoAnchorMiddle = 3
$msoAnchorTop = 1
$msoEditingAuto = 0
$msoSegmentLine = 0
$ppFixedFormatTypePDF = 2

$ppt = $null
$pres = $null
try {
    $ppt = New-Object -ComObject PowerPoint.Application
    # Note: PowerPoint COM requires Visible=$true or WindowState minimized on some Office builds;
    # Opening with WithWindow=$false keeps it completely headless and clean!
    $pres = $ppt.Presentations.Add($msoFalse)

    # Exact IEEE single-column slide size: 3.50 x 1.85 in (252.0 x 133.2 pt)
    $pres.PageSetup.SlideWidth  = 252.0
    $pres.PageSetup.SlideHeight = 133.2

    $slide = $pres.Slides.Add(1, 12) # ppLayoutBlank = 12
    $slide.FollowMasterBackground = $msoFalse
    $slide.Background.Fill.Solid()
    $slide.Background.Fill.ForeColor.RGB = $C_WHITE

    function Add-Box {
        param([double]$L, [double]$T, [double]$W, [double]$H, [int]$LineCol, [double]$LineWt = 0.85, [int]$FillCol = -1, [int]$DashStyle = 1)
        $s = $slide.Shapes.AddShape($msoShapeRectangle, $L, $T, $W, $H)
        if ($FillCol -ge 0) {
            $s.Fill.Visible = $msoTrue
            $s.Fill.Solid()
            $s.Fill.ForeColor.RGB = $FillCol
        } else {
            $s.Fill.Visible = $msoFalse
        }
        $s.Line.Visible = $msoTrue
        $s.Line.ForeColor.RGB = $LineCol
        $s.Line.Weight = $LineWt
        $s.Line.DashStyle = $DashStyle
        $s.Shadow.Visible = $msoFalse
        return $s
    }

    function Add-Line {
        param([double]$X1, [double]$Y1, [double]$X2, [double]$Y2, [int]$Col = $C_BLACK, [double]$Wt = 0.8, [int]$EndArrow = 1, [int]$BeginArrow = 1, [int]$Dash = 1)
        $ln = $slide.Shapes.AddLine($X1, $Y1, $X2, $Y2)
        $ln.Line.ForeColor.RGB = $Col
        $ln.Line.Weight = $Wt
        $ln.Line.DashStyle = $Dash
        $ln.Line.EndArrowheadStyle = $EndArrow
        $ln.Line.BeginArrowheadStyle = $BeginArrow
        if ($EndArrow -ne 1) {
            $ln.Line.EndArrowheadLength = 2  # msoArrowheadShort=1, Medium=2
            $ln.Line.EndArrowheadWidth  = 2
        }
        if ($BeginArrow -ne 1) {
            $ln.Line.BeginArrowheadLength = 2
            $ln.Line.BeginArrowheadWidth  = 2
        }
        $ln.Shadow.Visible = $msoFalse
        return $ln
    }

    function Add-Circle {
        param([double]$CX, [double]$CY, [double]$D, [int]$LineCol = $C_BLACK, [double]$Wt = 0.85, [int]$FillCol = $C_WHITE)
        $s = $slide.Shapes.AddShape($msoShapeOval, $CX - $D/2.0, $CY - $D/2.0, $D, $D)
        $s.Fill.Visible = $msoTrue
        $s.Fill.Solid()
        $s.Fill.ForeColor.RGB = $FillCol
        if ($Wt -gt 0) {
            $s.Line.Visible = $msoTrue
            $s.Line.ForeColor.RGB = $LineCol
            $s.Line.Weight = $Wt
        } else {
            $s.Line.Visible = $msoFalse
        }
        $s.Shadow.Visible = $msoFalse
        return $s
    }

    function Add-RichLabel {
        param(
            [double]$L, [double]$T, [double]$W, [double]$H,
            [object[]]$Runs,   # array of hashtables: @{t="text"; b=$false; i=$false; sub=$false; sup=$false; sz=8.0; col=$C_BLACK}
            [int]$Align = $ppAlignCenter,
            [int]$VAnchor = $msoAnchorMiddle
        )
        $tb = $slide.Shapes.AddTextbox($msoTextOrientationHorizontal, $L, $T, $W, $H)
        $tb.Line.Visible = $msoFalse
        $tb.Fill.Visible = $msoFalse
        $tb.TextFrame.AutoSize     = 0   # ppAutoSizeNone: keep exact specified box width for true centering!
        $tb.TextFrame.MarginLeft   = 0
        $tb.TextFrame.MarginRight  = 0
        $tb.TextFrame.MarginTop    = 0
        $tb.TextFrame.MarginBottom = 0
        $tb.TextFrame.WordWrap     = $msoFalse
        $tb.TextFrame.VerticalAnchor = $VAnchor
        $tr = $tb.TextFrame.TextRange
        $fullText = ""
        foreach ($r in $Runs) { $fullText += $r.t }
        $tr.Text = $fullText
        $tr.ParagraphFormat.Alignment = $Align
        $tr.Font.Name = "Times New Roman"
        $pos = 1
        foreach ($r in $Runs) {
            $len = $r.t.Length
            if ($len -gt 0) {
                $seg = $tr.Characters($pos, $len)
                $seg.Font.Name = "Times New Roman"
                $seg.Font.Size = if ($r.ContainsKey("sz")) { $r.sz } else { 7.5 }
                $seg.Font.Color.RGB = if ($r.ContainsKey("col")) { $r.col } else { $C_BLACK }
                $seg.Font.Bold   = if ($r.b) { $msoTrue } else { $msoFalse }
                $seg.Font.Italic = if ($r.i) { $msoTrue } else { $msoFalse }
                if ($r.sub) { $seg.Font.Subscript   = $msoTrue; $seg.Font.BaselineOffset = -0.25 }
                if ($r.sup) { $seg.Font.Superscript = $msoTrue; $seg.Font.BaselineOffset =  0.32 }
            }
            $pos += $len
        }
        return $tb
    }

    function Add-Polyline {
        param([object[]]$Pts, [int]$Col = $C_BLACK, [double]$Wt = 0.85)
        $fb = $slide.Shapes.BuildFreeform($msoEditingAuto, [single]$Pts[0][0], [single]$Pts[0][1])
        for ($k = 1; $k -lt $Pts.Count; $k++) {
            $fb.AddNodes($msoSegmentLine, $msoEditingAuto, [single]$Pts[$k][0], [single]$Pts[$k][1])
        }
        $shp = $fb.ConvertToShape()
        $shp.Fill.Visible = $msoFalse
        $shp.Line.Visible = $msoTrue
        $shp.Line.ForeColor.RGB = $Col
        $shp.Line.Weight = $Wt
        $shp.Shadow.Visible = $msoFalse
        return $shp
    }

    # ==========================================================================
    # 1. TRANSMITTER BLOCK (Sharp IEEE PowerPoint block, white fill, crisp border)
    # ==========================================================================
    Add-Box -L 5 -T 10 -W 68 -H 112 -LineCol $C_BLACK -LineWt 0.9 -FillCol $C_WHITE | Out-Null
    Add-Line -X1 5 -Y1 31 -X2 73 -Y2 31 -Col $C_BLACK -Wt 0.65 | Out-Null

    Add-RichLabel -L 5 -T 10 -W 68 -H 11 -Runs @(@{t="Transmitter"; b=$true; sz=8.0; col=$C_BLUE}) | Out-Null
    Add-RichLabel -L 5 -T 20 -W 68 -H 10 -Runs @(
        @{t="N"; i=$true; sz=6.8; col=$C_DARK},
        @{t=" = 16 tones / DMPT"; sz=6.8; col=$C_DARK}
    ) | Out-Null

    # Tone rows inside Tx block
    $phi = [char]0x03C6
    $psi = [char]0x03C8
    $tau = [char]0x03C4
    $del = [char]0x0394
    $ohm = [char]0x03A9
    $mu  = [char]0x03BC
    $le  = [char]0x2264
    $ge  = [char]0x2265
    $min = [char]0x2212
    $sq  = [char]0x221A
    $vdot = [char]0x22EE
    $nrm = [char]0x2016

    Add-RichLabel -L 8 -T 37 -W 62 -H 12 -Align $ppAlignLeft -Runs @(
        @{t="f"; i=$true; sz=7.2}, @{t="0"; sub=$true; sz=7.2}, @{t=":  "; sz=7.2},
        @{t="s"; i=$true; sz=7.2}, @{t="0"; sub=$true; sz=7.2},
        @{t="e"; i=$true; sz=7.2}, @{t="j"; i=$true; sup=$true; sz=7.2}, @{t=$phi; i=$true; sup=$true; sz=7.2}, @{t="0"; sup=$true; sz=6.0}
    ) | Out-Null

    Add-RichLabel -L 5 -T 52 -W 68 -H 12 -Runs @(@{t=$vdot; sz=9.0; col=$C_GRAY}) | Out-Null

    Add-RichLabel -L 8 -T 66 -W 62 -H 12 -Align $ppAlignLeft -Runs @(
        @{t="f"; i=$true; sz=7.2}, @{t="15"; sub=$true; sz=7.2}, @{t=": "; sz=7.2},
        @{t="s"; i=$true; sz=7.2}, @{t="15"; sub=$true; sz=7.2},
        @{t="e"; i=$true; sz=7.2}, @{t="j"; i=$true; sup=$true; sz=7.2}, @{t=$phi; i=$true; sup=$true; sz=7.2}, @{t="15"; sup=$true; sz=5.8}
    ) | Out-Null

    Add-Line -X1 10 -Y1 84 -X2 68 -Y2 84 -Col $C_GRAY -Wt 0.5 -Dash $msoLineDash | Out-Null

    Add-RichLabel -L 5 -T 87 -W 68 -H 11 -Runs @(
        @{t="f"; i=$true; sz=6.8; col=$C_DARK}, @{t="j"; i=$true; sub=$true; sz=6.8; col=$C_DARK},
        @{t=" = "; sz=6.8; col=$C_DARK},
        @{t="k"; i=$true; sz=6.8; col=$C_DARK}, @{t="j"; i=$true; sub=$true; sz=6.8; col=$C_DARK},
        @{t="$del"; sz=6.8; col=$C_DARK}, @{t="f"; i=$true; sz=6.8; col=$C_DARK}
    ) | Out-Null

    Add-RichLabel -L 5 -T 98 -W 68 -H 11 -Runs @(
        @{t="s"; i=$true; sz=6.8; col=$C_BLUE}, @{t=" = $sq"; sz=6.8; col=$C_BLUE},
        @{t="P"; i=$true; sz=6.8; col=$C_BLUE}, @{t="T"; i=$true; sub=$true; sz=6.8; col=$C_BLUE},
        @{t=" u"; i=$true; sz=6.8; col=$C_BLUE}
    ) | Out-Null

    Add-RichLabel -L 6 -T 107 -W 66 -H 11 -Runs @(
        @{t="u"; i=$true; sz=6.2; col=$C_DARK}, @{t=" $ge 0, ${nrm}"; sz=6.2; col=$C_DARK},
        @{t="u"; i=$true; sz=6.2; col=$C_DARK}, @{t="${nrm}"; sz=6.2; col=$C_DARK},
        @{t="2"; sub=$true; sz=6.2; col=$C_DARK}, @{t=" $le 1"; sz=6.2; col=$C_DARK}
    ) | Out-Null

    # ==========================================================================
    # 2. WIRELESS CHANNEL & COHERENT SUPERPOSITION
    # ==========================================================================
    $sumX = 112.0; $sumY = 58.0

    Add-RichLabel -L 74 -T 14 -W 52 -H 11 -Runs @(@{t="Channel"; b=$true; sz=7.4; col=$C_DARK}) | Out-Null

    # Channel arrows from Tx right edge (x=73) to coherent sum node (x=112, y=58)
    Add-Line -X1 73 -Y1 43 -X2 106 -Y2 55 -Col $C_BLACK -Wt 0.8 -EndArrow $msoArrowheadTriangle | Out-Null
    Add-Line -X1 73 -Y1 58 -X2 105 -Y2 58 -Col $C_GRAY  -Wt 0.7 -EndArrow $msoArrowheadTriangle -Dash $msoLineRoundDot | Out-Null
    Add-Line -X1 73 -Y1 73 -X2 106 -Y2 61 -Col $C_BLACK -Wt 0.8 -EndArrow $msoArrowheadTriangle | Out-Null

    Add-RichLabel -L 75 -T 30 -W 34 -H 11 -Runs @(
        @{t="h"; i=$true; sz=6.8}, @{t="0"; sub=$true; sz=6.8},
        @{t="e"; i=$true; sz=6.8}, @{t="j"; i=$true; sup=$true; sz=6.8}, @{t=$psi; i=$true; sup=$true; sz=6.8}, @{t="0"; sup=$true; sz=5.5}
    ) | Out-Null

    Add-RichLabel -L 74 -T 75 -W 36 -H 11 -Runs @(
        @{t="h"; i=$true; sz=6.8}, @{t="15"; sub=$true; sz=6.8},
        @{t="e"; i=$true; sz=6.8}, @{t="j"; i=$true; sup=$true; sz=6.8}, @{t=$psi; i=$true; sup=$true; sz=6.8}, @{t="15"; sup=$true; sz=5.4}
    ) | Out-Null

    # Phase alignment note cleanly centered in middle channel column
    Add-RichLabel -L 74 -T 92 -W 52 -H 10 -Runs @(@{t="Phase aligned:"; sz=6.2; col=$C_GRAY}) | Out-Null
    Add-RichLabel -L 74 -T 102 -W 52 -H 11 -Runs @(
        @{t=$phi; i=$true; sz=6.8; col=$C_BLUE}, @{t="j"; i=$true; sub=$true; sz=6.8; col=$C_BLUE},
        @{t=" = $min"; sz=6.8; col=$C_BLUE},
        @{t=$psi; i=$true; sz=6.8; col=$C_BLUE}, @{t="j"; i=$true; sub=$true; sz=6.8; col=$C_BLUE}
    ) | Out-Null

    # Summing node (+)
    $sumNode = Add-Circle -CX $sumX -CY $sumY -D 12.0 -LineCol $C_BLACK -Wt 0.85 -FillCol $C_WHITE
    Add-RichLabel -L ($sumX - 6) -T ($sumY - 6) -W 12 -H 12 -Runs @(@{t="+"; b=$true; sz=8.2}) | Out-Null

    # Arrow from sum node to Rectenna block
    Add-Line -X1 118 -Y1 58 -X2 128 -Y2 58 -Col $C_BLACK -Wt 0.85 -EndArrow $msoArrowheadTriangle | Out-Null

    # ==========================================================================
    # 3. SINGLE-DIODE RECTENNA CIRCUIT (Matched 50 Ohm Port -> v_in(tau) -> Diode -> LPF || R_L)
    # ==========================================================================
    Add-Box -L 128 -T 10 -W 119 -H 112 -LineCol $C_BLACK -LineWt 0.9 -FillCol $C_WHITE | Out-Null
    Add-Line -X1 128 -Y1 31 -X2 247 -Y2 31 -Col $C_BLACK -Wt 0.65 | Out-Null

    Add-RichLabel -L 129 -T 10 -W 117 -H 11 -Runs @(@{t="Single-Diode Rectenna"; b=$true; sz=7.8; col=$C_BLUE}) | Out-Null
    Add-RichLabel -L 129 -T 20 -W 117 -H 10 -Runs @(
        @{t="Matched "; sz=6.4; col=$C_DARK},
        @{t="R"; i=$true; sz=6.4; col=$C_DARK}, @{t="s"; i=$true; sub=$true; sz=6.4; col=$C_DARK},
        @{t=" = 50 $ohm port"; sz=6.4; col=$C_DARK}
    ) | Out-Null

    # Circuit rail coordinates
    $yTop = 53.0
    $yBot = 93.0
    $xSrc = 139.0
    $xVin = 152.0
    $xD1  = 164.0
    $xD2  = 175.0
    $xCap = 192.0
    $xRes = 219.0
    $xOut = 230.0

    # RF Voltage Source (matched 50 Ohm port driving node v_in(tau))
    Add-Line -X1 $xSrc -Y1 $yTop -X2 $xSrc -Y2 66.0 -Col $C_BLACK -Wt 0.85 | Out-Null
    Add-Circle -CX $xSrc -CY 73.0 -D 14.0 -LineCol $C_BLACK -Wt 0.85 -FillCol $C_WHITE | Out-Null
    # Clean sine wave inside voltage source circle
    $fbSin = $slide.Shapes.BuildFreeform($msoEditingAuto, [single]($xSrc - 4.2), [single]73.0)
    for ($k = 1; $k -lt 9; $k++) {
        $ang = (2.0 * [Math]::PI * $k) / 8.0
        $sx = ($xSrc - 4.2) + (8.4 * $k / 8.0)
        $sy = 73.0 - 2.6 * [Math]::Sin($ang)
        $fbSin.AddNodes($msoSegmentLine, $msoEditingAuto, [single]$sx, [single]$sy)
    }
    $sinShp = $fbSin.ConvertToShape()
    $sinShp.Fill.Visible = $msoFalse
    $sinShp.Line.Visible = $msoTrue
    $sinShp.Line.ForeColor.RGB = $C_BLACK
    $sinShp.Line.Weight = 0.75
    $sinShp.Shadow.Visible = $msoFalse
    Add-Line -X1 $xSrc -Y1 80.0 -X2 $xSrc -Y2 $yBot -Col $C_BLACK -Wt 0.85 | Out-Null

    # Top wire: Source -> anode node -> Diode
    Add-Line -X1 $xSrc -Y1 $yTop -X2 $xD1 -Y2 $yTop -Col $C_BLACK -Wt 0.85 | Out-Null
    # Bottom ground rail: Source -> C_LPF -> R_L -> output terminal
    Add-Line -X1 $xSrc -Y1 $yBot -X2 $xOut -Y2 $yBot -Col $C_BLACK -Wt 0.85 | Out-Null

    # Explicit diode anode node v_in(tau) cleanly left of diode
    Add-Circle -CX $xVin -CY $yTop -D 2.6 -LineCol $C_BLACK -Wt 0 -FillCol $C_BLACK | Out-Null
    Add-RichLabel -L 137 -T 37 -W 28 -H 11 -Runs @(
        @{t="v"; i=$true; sz=7.0}, @{t="in"; sub=$true; sz=6.8},
        @{t="("; sz=7.0}, @{t=$tau; i=$true; sz=7.0}, @{t=")"; sz=7.0}
    ) | Out-Null

    # Shockley Diode symbol (classic IEEE blue triangle + cathode bar)
    $fbD = $slide.Shapes.BuildFreeform($msoEditingAuto, [single]$xD1, [single]($yTop - 5.0))
    $fbD.AddNodes($msoSegmentLine, $msoEditingAuto, [single]$xD1, [single]($yTop + 5.0))
    $fbD.AddNodes($msoSegmentLine, $msoEditingAuto, [single]$xD2, [single]$yTop)
    $fbD.AddNodes($msoSegmentLine, $msoEditingAuto, [single]$xD1, [single]($yTop - 5.0))
    $diodeTri = $fbD.ConvertToShape()
    $diodeTri.Fill.Visible = $msoTrue
    $diodeTri.Fill.Solid()
    $diodeTri.Fill.ForeColor.RGB = $C_BLUE
    $diodeTri.Line.Visible = $msoTrue
    $diodeTri.Line.ForeColor.RGB = $C_BLUE
    $diodeTri.Line.Weight = 0.85
    $diodeTri.Shadow.Visible = $msoFalse

    # Diode cathode bar
    Add-Line -X1 $xD2 -Y1 ($yTop - 5.3) -X2 $xD2 -Y2 ($yTop + 5.3) -Col $C_BLUE -Wt 1.35 | Out-Null

    # Diode current arrow & label i_d(tau) cleanly stacked (zero overlap!)
    Add-RichLabel -L 174 -T 33 -W 22 -H 10 -Runs @(
        @{t="i"; i=$true; sz=6.8; col=$C_BLUE}, @{t="d"; i=$true; sub=$true; sz=6.6; col=$C_BLUE},
        @{t="("; sz=6.8; col=$C_BLUE}, @{t=$tau; i=$true; sz=6.8; col=$C_BLUE}, @{t=")"; sz=6.8; col=$C_BLUE}
    ) | Out-Null
    Add-Line -X1 178 -Y1 46.5 -X2 189 -Y2 46.5 -Col $C_BLUE -Wt 0.75 -EndArrow $msoArrowheadTriangle | Out-Null

    # Diode parameters neatly below diode (well left of capacitor plates at x=186.5!)
    Add-RichLabel -L 148 -T 62 -W 34 -H 10 -Runs @(
        @{t="I"; i=$true; sz=6.0; col=$C_GRAY}, @{t="s"; i=$true; sub=$true; sz=5.8; col=$C_GRAY},
        @{t=" = 5 ${mu}A"; sz=6.0; col=$C_GRAY}
    ) | Out-Null
    Add-RichLabel -L 148 -T 71 -W 34 -H 10 -Runs @(
        @{t="n"; i=$true; sz=6.0; col=$C_GRAY}, @{t="id"; sub=$true; sz=5.8; col=$C_GRAY},
        @{t=" = 1.05"; sz=6.0; col=$C_GRAY}
    ) | Out-Null

    # Wire from diode cathode to LPF, R_L, and output terminal
    Add-Line -X1 $xD2 -Y1 $yTop -X2 $xOut -Y2 $yTop -Col $C_BLACK -Wt 0.85 | Out-Null
    Add-Circle -CX $xCap -CY $yTop -D 2.4 -LineCol $C_BLACK -Wt 0 -FillCol $C_BLACK | Out-Null
    Add-Circle -CX $xCap -CY $yBot -D 2.4 -LineCol $C_BLACK -Wt 0 -FillCol $C_BLACK | Out-Null
    Add-Circle -CX $xRes -CY $yTop -D 2.4 -LineCol $C_BLACK -Wt 0 -FillCol $C_BLACK | Out-Null
    Add-Circle -CX $xRes -CY $yBot -D 2.4 -LineCol $C_BLACK -Wt 0 -FillCol $C_BLACK | Out-Null

    # Shunt LPF Capacitor C_LPF
    Add-Line -X1 $xCap -Y1 $yTop -X2 $xCap -Y2 70.0 -Col $C_BLACK -Wt 0.85 | Out-Null
    Add-Line -X1 ($xCap - 5.2) -Y1 70.0 -X2 ($xCap + 5.2) -Y2 70.0 -Col $C_BLACK -Wt 1.25 | Out-Null
    Add-Line -X1 ($xCap - 5.2) -Y1 74.5 -X2 ($xCap + 5.2) -Y2 74.5 -Col $C_BLACK -Wt 1.25 | Out-Null
    Add-Line -X1 $xCap -Y1 74.5 -X2 $xCap -Y2 $yBot -Col $C_BLACK -Wt 0.85 | Out-Null
    Add-RichLabel -L 172 -T 80 -W 18 -H 10 -Runs @(
        @{t="C"; i=$true; sz=6.3; col=$C_DARK}, @{t="LPF"; sub=$true; sz=5.6; col=$C_DARK}
    ) | Out-Null

    # Ground symbol under C_LPF
    Add-Line -X1 $xCap -Y1 $yBot -X2 $xCap -Y2 98.5 -Col $C_BLACK -Wt 0.8 | Out-Null
    Add-Line -X1 ($xCap - 4.8) -Y1 98.5 -X2 ($xCap + 4.8) -Y2 98.5 -Col $C_BLACK -Wt 0.9 | Out-Null
    Add-Line -X1 ($xCap - 3.0) -Y1 101.0 -X2 ($xCap + 3.0) -Y2 101.0 -Col $C_BLACK -Wt 0.8 | Out-Null
    Add-Line -X1 ($xCap - 1.3) -Y1 103.5 -X2 ($xCap + 1.3) -Y2 103.5 -Col $C_BLACK -Wt 0.7 | Out-Null

    # Shunt Load Resistor R_L (classic EE zigzag)
    $fbR = $slide.Shapes.BuildFreeform($msoEditingAuto, [single]$xRes, [single]$yTop)
    $fbR.AddNodes($msoSegmentLine, $msoEditingAuto, [single]$xRes, [single]61.5)
    $fbR.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($xRes + 3.0), [single]63.5)
    $fbR.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($xRes - 3.0), [single]67.2)
    $fbR.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($xRes + 3.0), [single]70.9)
    $fbR.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($xRes - 3.0), [single]74.6)
    $fbR.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($xRes + 3.0), [single]78.3)
    $fbR.AddNodes($msoSegmentLine, $msoEditingAuto, [single]($xRes - 3.0), [single]82.0)
    $fbR.AddNodes($msoSegmentLine, $msoEditingAuto, [single]$xRes, [single]84.0)
    $fbR.AddNodes($msoSegmentLine, $msoEditingAuto, [single]$xRes, [single]$yBot)
    $resShp = $fbR.ConvertToShape()
    $resShp.Fill.Visible = $msoFalse
    $resShp.Line.Visible = $msoTrue
    $resShp.Line.ForeColor.RGB = $C_BLACK
    $resShp.Line.Weight = 0.85
    $resShp.Shadow.Visible = $msoFalse

    # R_L label cleanly centered in gap [198..215] between C_LPF and R_L (zero overlap!)
    Add-RichLabel -L 198 -T 58 -W 18 -H 10 -Runs @(
        @{t="R"; i=$true; sz=6.6; col=$C_DARK}, @{t="L"; i=$true; sub=$true; sz=6.4; col=$C_DARK}
    ) | Out-Null
    Add-RichLabel -L 197 -T 67 -W 20 -H 9 -Runs @(@{t="1.6 k$ohm"; sz=5.5; col=$C_GRAY}) | Out-Null

    # Output DC terminals & v_out label cleanly inside x=247 border
    Add-Circle -CX $xOut -CY $yTop -D 2.8 -LineCol $C_BLACK -Wt 0.8 -FillCol $C_WHITE | Out-Null
    Add-Circle -CX $xOut -CY $yBot -D 2.8 -LineCol $C_BLACK -Wt 0.8 -FillCol $C_WHITE | Out-Null
    Add-RichLabel -L 231 -T 56 -W 14 -H 9 -Runs @(@{t="+"; b=$true; sz=7.2; col=$C_ORANGE}) | Out-Null
    Add-RichLabel -L 228 -T 67 -W 18 -H 11 -Runs @(
        @{t="v"; i=$true; sz=7.0; col=$C_ORANGE}, @{t="out"; sub=$true; sz=6.4; col=$C_ORANGE}
    ) | Out-Null
    Add-RichLabel -L 231 -T 79 -W 14 -H 9 -Runs @(@{t=$min; b=$true; sz=7.2; col=$C_ORANGE}) | Out-Null

    # Bottom DC power equation cleanly inside rectenna box
    Add-RichLabel -L 129 -T 107 -W 117 -H 12 -Runs @(
        @{t="P"; i=$true; sz=6.8; col=$C_DARK}, @{t="dc"; sub=$true; sz=6.4; col=$C_DARK},
        @{t=" = "; sz=6.8; col=$C_DARK},
        @{t="v"; i=$true; sz=6.8; col=$C_DARK}, @{t="out"; sub=$true; sz=6.0; col=$C_DARK}, @{t="2"; sup=$true; sz=6.0; col=$C_DARK},
        @{t=" / "; sz=6.8; col=$C_DARK},
        @{t="R"; i=$true; sz=6.8; col=$C_DARK}, @{t="L"; i=$true; sub=$true; sz=6.4; col=$C_DARK}
    ) | Out-Null

    # Save native PowerPoint (.pptx), export vector PDF, and export 300-DPI PNG (1050 x 555 px)
    $pres.SaveAs($PptxPath)
    $pres.SaveAs($PdfPath, 32)   # ppSaveAsPDF = 32 (vector PDF)
    $slide.Export($PngPath, "PNG", 1050, 555)

    Write-Host "SUCCESS: Saved $PptxPath"
    Write-Host "SUCCESS: Exported vector $PdfPath"
    Write-Host "SUCCESS: Exported 300-DPI $PngPath (1050 x 555 px)"
}
finally {
    if ($pres -ne $null) {
        try { $pres.Close() } catch {}
    }
    if ($ppt -ne $null) {
        try { $ppt.Quit() } catch {}
    }
    [System.GC]::Collect()
    [System.GC]::WaitForPendingFinalizers()
}
