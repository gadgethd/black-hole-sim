param([string]$SourcePng, [string]$Target)
$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.Drawing
$source = [Drawing.Image]::FromFile($SourcePng)
$output = [IO.BinaryWriter]::new([IO.File]::Create($Target))
try {
    $sizes = 16, 24, 32, 48, 64, 128, 256
    $output.Write([uint16]0)
    $output.Write([uint16]1)
    $output.Write([uint16]$sizes.Length)
    $offset = 6 + 16 * $sizes.Length
    foreach ($size in $sizes) {
        $bitmap = [Drawing.Bitmap]::new($size, $size)
        $graphics = [Drawing.Graphics]::FromImage($bitmap)
        $png = [IO.MemoryStream]::new()
        try {
            $graphics.InterpolationMode = [Drawing.Drawing2D.InterpolationMode]::HighQualityBicubic
            $graphics.DrawImage($source, 0, 0, $size, $size)
            $bitmap.Save($png, [Drawing.Imaging.ImageFormat]::Png)
            $output.Write([byte]($size % 256))
            $output.Write([byte]($size % 256))
            $output.Write([uint16]0)
            $output.Write([uint16]1)
            $output.Write([uint16]32)
            $output.Write([uint32]$png.Length)
            $output.Write([uint32]$offset)
            $directory = $output.BaseStream.Position
            $output.BaseStream.Position = $offset
            $output.Write($png.ToArray())
            $offset += $png.Length
            $output.BaseStream.Position = $directory
        } finally {
            $png.Dispose()
            $graphics.Dispose()
            $bitmap.Dispose()
        }
    }
} finally {
    $output.Dispose()
    $source.Dispose()
}
