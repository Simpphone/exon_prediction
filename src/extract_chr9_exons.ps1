& {
    $ErrorActionPreference = 'Stop'

    function Open-GzipText($path) {
        $file = [IO.File]::OpenRead((Resolve-Path -LiteralPath $path).Path)
        $gzip = [IO.Compression.GZipStream]::new(
            $file, [IO.Compression.CompressionMode]::Decompress
        )
        [IO.StreamReader]::new($gzip)
    }

    $fasta = 'data\raw\Homo_sapiens.GRCh38.dna.chromosome.9.fa.gz'
    $gtf = 'data\raw\Homo_sapiens.GRCh38.112.chr.gtf.gz'
    $output = Join-Path (Get-Location).Path 'data\processed\chr9_exons.tsv'

    if (Test-Path -LiteralPath $output) {
        throw "Output already exists: $output"
    }

    Write-Host 'Reading chromosome 9 FASTA...'
    $reader = Open-GzipText $fasta
    try {
        $header = $reader.ReadLine()
        if ($header -notmatch '^>9\s.*chromosome:GRCh38:9:1:(\d+):1(?:\s|$)') {
            throw "Unexpected FASTA header: $header"
        }
        $expectedLength = [int]$Matches[1]
        $bases = [Text.StringBuilder]::new($expectedLength)
        while (($line = $reader.ReadLine()) -ne $null) {
            if ($line.StartsWith('>')) { throw 'Unexpected second FASTA record.' }
            [void]$bases.Append($line.Trim())
        }
        if ($bases.Length -ne $expectedLength) {
            throw 'FASTA length does not match its header.'
        }
        $sequence = $bases.ToString()
        $bases = $null
    } finally {
        $reader.Dispose()
    }

    Write-Host 'Filtering exon rows and checking sequences...'
    $rows = [Collections.Generic.List[string]]::new()
    $rows.Add("chromosome`tstart`tend`tstrand`tgene_id`ttranscript_id")
    $example = $null
    $reader = Open-GzipText $gtf
    try {
        while (($line = $reader.ReadLine()) -ne $null) {
            if (!$line.StartsWith("9`t")) { continue }
            $columns = $line.Split("`t")
            if ($columns[2] -ne 'exon') { continue }

            $start = [int]$columns[3]
            $end = [int]$columns[4]
            if ($start -lt 1 -or $end -lt $start -or $end -gt $sequence.Length) {
                throw "Exon outside FASTA bounds: 9:$start-$end"
            }

            $length = $end - $start + 1
            $exon = $sequence.Substring($start - 1, $length)
            if ($exon.Length -ne $length) {
                throw "Sequence length mismatch: 9:$start-$end"
            }

            $strand = $columns[6]
            $gene = [regex]::Match($columns[8], '\bgene_id "([^"]+)"').Groups[1].Value
            $transcript = [regex]::Match($columns[8], '\btranscript_id "([^"]+)"').Groups[1].Value
            if (!$gene -or !$transcript) {
                throw "Missing gene or transcript ID: 9:$start-$end"
            }

            $rows.Add("9`t$start`t$end`t$strand`t$gene`t$transcript")
            if ($null -eq $example) {
                $preview = $exon.Substring(0, [Math]::Min(30, $length))
                $example = "Example 9:$start-$end ($length bases): $preview"
            }
        }
    } finally {
        $reader.Dispose()
    }

    if ($rows.Count -eq 1) { throw 'No chromosome 9 exon rows found.' }

    [void][IO.Directory]::CreateDirectory((Split-Path -Parent $output))
    $stream = [IO.File]::Open($output, [IO.FileMode]::CreateNew)
    $writer = [IO.StreamWriter]::new($stream)
    try {
        foreach ($row in $rows) { $writer.WriteLine($row) }
    } finally {
        $writer.Dispose()
    }

    Write-Host "Saved: $output"
    Write-Host "Checked exon rows: $($rows.Count - 1)"
    Write-Host $example
}