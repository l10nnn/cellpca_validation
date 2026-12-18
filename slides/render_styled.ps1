# Export slides/Team4_Slides_Styled.pptx to PDF via PowerPoint COM,
# copy to submission/Team4_Slides_Styled.pdf, and render PNG previews for visual QA.
$py = @(".venv\Scripts\python.exe", "..\.venv\Scripts\python.exe") | Where-Object { Test-Path $_ } | Select-Object -First 1
if (-not $py) { $py = "python" }
$pptx = (Resolve-Path "slides\Team4_Slides_Styled.pptx").Path
$pdf = $pptx -replace '\.pptx$', '.pdf'
$pp = New-Object -ComObject PowerPoint.Application
$pres = $pp.Presentations.Open($pptx, $true, $false, $false)
$pres.SaveAs($pdf, 32)  # 32 = ppSaveAsPDF
$pres.Close()
$pp.Quit()
New-Item -ItemType Directory -Force -Path "submission" | Out-Null
Copy-Item $pdf "submission\Team4_Slides_Styled.pdf" -Force
& $py -c "import pymupdf, pathlib; d=pathlib.Path('slides/png_styled'); d.mkdir(exist_ok=True); [f.unlink() for f in d.glob('*.png')]; doc=pymupdf.open('slides/Team4_Slides_Styled.pdf'); [pg.get_pixmap(dpi=130).save(d/f'slide_{i+1}.png') for i,pg in enumerate(doc)]; print('Rendered', len(doc), 'styled slides to slides/png_styled')"
