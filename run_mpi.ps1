<#
Benchmark local: sequencial x OpenMP x MS-MPI, com Intel PCM.
Windows PowerShell 5.1 / PowerShell 7. Execute na pasta dos tres .exe.
  .\run_mpi.ps1 -Rapido
  .\run_mpi.ps1
  .\run_mpi.ps1 -Affinity
  .\run_mpi.ps1 -Rapido -Sintetica -Processos '1,2,4'
Energia indisponivel interrompe por padrao (use -PermitirSemEnergia para
coletar apenas o que estiver disponivel). Nao use --save/--validar nas rodadas.
O total interno e a soma das quatro etapas, nao a duracao do executavel.
#>
[CmdletBinding()]
param(
    [ValidateRange(1,10000)][int]$Reps = 10,
    [string]$Imagens = 'montanha_4k,montanha2_4k',
    [string]$Raios = '3,5,7',
    [string]$Processos = '1,2,4,8,16',
    [ValidateRange(0,100000)][double]$Sigma = 25,
    [int]$Seed = 2026,
    [switch]$Affinity,
    [switch]$Rapido,
    [switch]$Sintetica,
    [ValidateRange(16,16384)][int]$Largura = 200,
    [ValidateRange(16,16384)][int]$Altura = 150,
    [switch]$PularValidacao,
    [switch]$PularAquecimento,
    [switch]$SemPausa,
    [switch]$PermitirSemEnergia
)
$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath $PSScriptRoot
$inv = [Globalization.CultureInfo]::InvariantCulture
if ($Rapido) {
    if (-not $PSBoundParameters.ContainsKey('Reps')) { $Reps = 3 }
    if (-not $PSBoundParameters.ContainsKey('Raios')) { $Raios = '3' }
    if (-not $PSBoundParameters.ContainsKey('Imagens')) { $Imagens = 'montanha2_4k' }
    $SemPausa = $true
}
$listaRaio = @($Raios -split ',' | ForEach-Object { [int]$_.Trim() } | Select-Object -Unique)
$listaP = @($Processos -split ',' | ForEach-Object { [int]$_.Trim() } | Select-Object -Unique)
if (@($listaRaio | Where-Object { $_ -lt 1 }).Count -or @($listaP | Where-Object { $_ -lt 1 }).Count) { throw 'Raios e processos devem ser positivos.' }
$listaImg = @($Imagens -split ',' | ForEach-Object { $_.Trim() } | Select-Object -Unique)
if ($Sintetica) { $listaImg = @("sintetica_${Largura}x${Altura}") }
$sig = $Sigma.ToString('0.################', $inv)
$exeSeq = '.\bilateral_seq.exe'; $exeOmp = '.\bilateral_omp.exe'; $exeMpi = '.\bilateral_mpi.exe'
foreach ($e in @($exeSeq, $exeOmp, $exeMpi)) {
    if (-not (Test-Path -LiteralPath $e -PathType Leaf)) { throw "$e nao encontrado. Recompile os tres fontes atuais." }
}
if (-not (Test-Path -LiteralPath '.\pcm_energy.dll' -PathType Leaf)) {
    if (-not $PermitirSemEnergia) { throw 'pcm_energy.dll ausente. Coloque-a junto aos executaveis.' }
    Write-Warning 'pcm_energy.dll ausente; energia pode ficar indisponivel.'
}
if (-not $Sintetica) {
    foreach ($i in $listaImg) {
        if ([string]::IsNullOrWhiteSpace($i) -or $i -match '[\\/:*?"<>|]') { throw "Nome de imagem invalido: $i" }
        if (-not (Test-Path -LiteralPath "imagens\$i.ppm" -PathType Leaf)) { throw "imagens\$i.ppm nao encontrada." }
    }
}
$cmd = Get-Command mpiexec.exe -CommandType Application -ErrorAction SilentlyContinue | Select-Object -First 1
$mpiexec = if ($cmd) { $cmd.Source } else { 'C:\Program Files\Microsoft MPI\Bin\mpiexec.exe' }
if (-not (Test-Path -LiteralPath $mpiexec -PathType Leaf)) { throw 'mpiexec.exe nao encontrado. Instale MS-MPI.' }
try {
    $bat = Get-CimInstance -Namespace root/wmi -ClassName BatteryStatus -ErrorAction Stop | Select-Object -First 1
    if ($bat -and $bat.PowerOnline -eq $false) { Write-Warning 'Notebook na bateria. Ligue na tomada antes de medir.' }
} catch { }
$configs = @('seq')
foreach ($p in $listaP) { $configs += "omp$p"; $configs += "mpi$p" }
if ($Affinity) { foreach ($p in $listaP) { if ($p -gt 1) { $configs += "mpia$p" } } }
$carimbo = Get-Date -Format 'yyyyMMdd_HHmmss_fff'
$pasta = Join-Path $PSScriptRoot "logs_mpi_$carimbo"
New-Item -ItemType Directory -Path $pasta | Out-Null
$csv = Join-Path $pasta 'resumo_mpi.csv'
$logDir = Join-Path $pasta 'execucoes'
New-Item -ItemType Directory -Path $logDir | Out-Null
$metadata = [ordered]@{ data = (Get-Date -Format o); repeticoes = $Reps; imagens = $listaImg; raios = $listaRaio; processos = $listaP; configs = $configs; sigma = $sig; seed = $Seed; sintetica = [bool]$Sintetica; afinidade = [bool]$Affinity; permitir_sem_energia = [bool]$PermitirSemEnergia; pular_validacao = [bool]$PularValidacao; pular_aquecimento = [bool]$PularAquecimento; mpiexec = $mpiexec; computador = $env:COMPUTERNAME; cpus_logicas = [Environment]::ProcessorCount; versao_powershell = $PSVersionTable.PSVersion.ToString() }
$hashes = [ordered]@{}
foreach ($f in @($exeSeq,$exeOmp,$exeMpi,'.\pcm_energy.dll')) {
    if (Test-Path -LiteralPath $f -PathType Leaf) { $hashes[$f] = (Get-FileHash -LiteralPath $f -Algorithm SHA256).Hash }
}
$metadata['sha256'] = $hashes
$metadata | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath (Join-Path $pasta 'metadados.json') -Encoding UTF8

# Os fontes imprimem numeros decimais com ponto e 6 casas para tempo/energia.
$num = '[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?'
function Read-Number([string]$s) {
    $v = [double]::Parse($s, $inv)
    if ([double]::IsNaN($v) -or [double]::IsInfinity($v)) { throw "Numero invalido: $s" }
    return $v
}
function Format-Number($v) {
    if ($null -eq $v) { return '' }
    return ([double]$v).ToString('0.###############', $inv)
}
function Read-Stage([string]$texto, [string]$rotulo, [switch]$Opcional) {
    $rx = '(?m)^\s*' + [regex]::Escape($rotulo) + '\s+tempo:\s*(' + $num + ')\s*s\s*\|\s*energia:\s*(?:(' + $num + ')\s*J|indisponivel)\s*$'
    $m = [regex]::Match($texto, $rx)
    if (-not $m.Success) { if ($Opcional) { return $null }; throw "Linha ausente ou invalida: $rotulo" }
    $t = Read-Number $m.Groups[1].Value
    if ($t -lt 0) { throw "Tempo negativo em $rotulo" }
    $e = $null
    if ($m.Groups[2].Success) { $v = Read-Number $m.Groups[2].Value; if ($v -ge 0) { $e = $v } }
    return [pscustomobject]@{ Tempo = $t; Energia = $e }
}
function Read-Metric([string]$texto, [string]$prefixo, [switch]$Opcional) {
    $m = [regex]::Match($texto, '(?m)^\s*' + $prefixo + '\s*(' + $num + ')')
    if ($m.Success) { return (Read-Number $m.Groups[1].Value) }
    if (-not $Opcional) { throw "Metrica ausente: $prefixo" }
    return $null
}
function Invoke-Run {
    param([string]$Config, [string]$Img, [int]$Raio, [string]$Log, [switch]$Validar, [switch]$ValidacaoSintetica)
    $argsDados = if ($Sintetica -or $ValidacaoSintetica) {
        if ($ValidacaoSintetica) { @('--sintetica','200','151') } else { @('--sintetica',"$Largura","$Altura") }
    } else { @('imagens\' + $Img + '.ppm') }
    $baseArgs = @("$Raio") + @($argsDados) + @($sig)
    if ($Config -eq 'seq') { $prog = $exeSeq; $argLista = @('1') + $baseArgs }
    elseif ($Config -match '^omp(\d+)$') { $prog = $exeOmp; $argLista = @($Matches[1]) + $baseArgs }
    elseif ($Config -match '^mpia(\d+)$') { $prog = $mpiexec; $argLista = @('-affinity','-n',$Matches[1],$exeMpi) + $baseArgs }
    elseif ($Config -match '^mpi(\d+)$') { $prog = $mpiexec; $argLista = @('-n',$Matches[1],$exeMpi) + $baseArgs }
    else { throw "Config invalida: $Config" }
    if ($Validar) { $argLista += '--validar' }
    # Start-Process junta os argumentos; preservar nomes com espacos.
    $argTexto = ($argLista | ForEach-Object { if ($_ -match '\s') { '"' + $_ + '"' } else { $_ } }) -join ' '
    $so = [IO.Path]::GetTempFileName(); $se = [IO.Path]::GetTempFileName()
    $sw = [Diagnostics.Stopwatch]::StartNew()
    try {
        $proc = Start-Process -FilePath $prog -ArgumentList $argTexto -WorkingDirectory $PSScriptRoot -NoNewWindow -Wait -PassThru -RedirectStandardOutput $so -RedirectStandardError $se
        $proc.WaitForExit(); $sw.Stop()
        $codigo = $proc.ExitCode
        $texto = [string](Get-Content -LiteralPath $so -Raw) + "`n" + [string](Get-Content -LiteralPath $se -Raw)
        @("COMANDO: $prog $argTexto", "EXIT: $codigo", "TEMPO EXTERNO: $(Format-Number $sw.Elapsed.TotalSeconds) s", $texto) | Set-Content -LiteralPath $Log -Encoding UTF8
    } finally { Remove-Item -LiteralPath $so,$se -ErrorAction SilentlyContinue }
    if ($codigo -ne 0) { throw "Falha (exit $codigo). Veja $Log" }
    if ($Validar -and $texto -notmatch 'Validacao \(MPI vs sequencial\):[^\r\n]*-> OK') { throw "Validacao MPI falhou. Veja $Log" }
    try {
        $ent = Read-Stage $texto 'Entrada:'
        $gau = Read-Stage $texto 'Filtro gaussiano:'
        $fil = Read-Stage $texto 'Filtro bilateral:'
        $psn = Read-Stage $texto 'Calculo do PSNR:'
        $tot = Read-Stage $texto 'Totais:' -Opcional
        $tempo = $ent.Tempo + $gau.Tempo + $fil.Tempo + $psn.Tempo
        $energia = $null
        if ($null -ne $ent.Energia -and $null -ne $gau.Energia -and $null -ne $fil.Energia -and $null -ne $psn.Energia) { $energia = $ent.Energia + $gau.Energia + $fil.Energia + $psn.Energia }
        # A soma de numeros arredondados pode divergir alguns microssegundos/microjoules.
        if ($null -ne $tot) {
            if ([math]::Abs($tot.Tempo - $tempo) -gt 0.000004) { throw 'Total de tempo inconsistente.' }
            $tempo = $tot.Tempo
            if ($null -ne $energia -and $null -ne $tot.Energia) {
                if ([math]::Abs($tot.Energia - $energia) -gt 0.000004) { throw 'Total de energia inconsistente.' }
                $energia = $tot.Energia
            }
        }
        $status = if ($null -eq $energia) { 'incompleta' } else { 'ok' }
        if ($status -ne 'ok') {
            if (-not $PermitirSemEnergia) { throw 'Energia PCM indisponivel em uma ou mais etapas. Verifique DLL, driver e permissoes.' }
            Write-Warning "Energia incompleta: $Config. Veja $Log"
        }
        $psnrB = Read-Metric $texto 'PSNR bilateral vs original\s*=\s*'
        $psnrG = Read-Metric $texto 'PSNR gaussian vs original\s*=\s*'
        $calc = $null; $com = $null; $des = $null
        if ($Config -match '^mpi') {
            $calc = Read-Metric $texto 'calculo \(max proc\.\):\s*tempo:\s*'
            $com = Read-Metric $texto 'comunicacao\+espera:\s*tempo:\s*'
            $m = [regex]::Match($texto, 'desequilibrio\s+(' + $num + ')%')
            if ($m.Success) { $des = Read-Number $m.Groups[1].Value }
        }
        return [pscustomobject]@{ Entrada=$ent; Gaussiano=$gau; Filtro=$fil; Psnr=$psn; TempoTotal=$tempo; EnergiaTotal=$energia; TempoExterno=$sw.Elapsed.TotalSeconds; PsnrB=$psnrB; PsnrG=$psnrG; Calculo=$calc; Comunicacao=$com; Desequilibrio=$des; Status=$status }
    } catch { throw "Falha ao interpretar $Config : $($_.Exception.Message) Veja $Log" }
}
$total = $listaImg.Count * $listaRaio.Count * $Reps * $configs.Count
Write-Host "Execucoes medidas: $total | Configuracoes: $($configs -join ', ')"
Write-Host "Logs: $pasta"
if (-not $SemPausa) { Read-Host 'Notebook na tomada, outros programas fechados. Enter para comecar' | Out-Null }
# Validacao pequena, fora da amostra: cada quantidade de processos (inclui 3 para testar resto).
if (-not $PularValidacao) {
    foreach ($cfg in @(@('mpi3') + @($configs | Where-Object { $_ -match '^mpi' }) | Select-Object -Unique)) {
        $null = Invoke-Run -Config $cfg -Img $listaImg[0] -Raio 3 -Log (Join-Path $logDir "validacao_$cfg.txt") -Validar -ValidacaoSintetica
        Write-Host "Validacao $cfg : OK"
    }
}
$rng = [System.Random]::new($Seed)
$feitas = 0
foreach ($img in $listaImg) {
    foreach ($raio in $listaRaio) {
        $tag = "${img}_K${raio}"
        if (-not $PularAquecimento) {
            foreach ($cfg in $configs) {
                $null = Invoke-Run -Config $cfg -Img $img -Raio $raio -Log (Join-Path $logDir "${tag}_${cfg}_aquecimento.txt")
            }
        }
        for ($rep=1; $rep -le $Reps; $rep++) {
            # Fisher-Yates: mesma semente, ordem aleatoria por bloco de repeticao.
            $ordem = @($configs | ForEach-Object { $_ })
            for ($j=$ordem.Count-1; $j -gt 0; $j--) { $k=$rng.Next($j+1); $tmp=$ordem[$j]; $ordem[$j]=$ordem[$k]; $ordem[$k]=$tmp }
            $pos=0
            foreach ($cfg in $ordem) {
                $pos++
                $logName = "${tag}_${cfg}_rep${rep}.txt"
                $r = Invoke-Run -Config $cfg -Img $img -Raio $raio -Log (Join-Path $logDir $logName)
                $np = if ($cfg -eq 'seq') { 1 } else { [int]($cfg -replace '^\D+','') }
                $row = [pscustomobject][ordered]@{
                    imagem=$img; raio=$raio; sigma=$sig; config=$cfg; processos=$np; repeticao=$rep; posicao=$pos
                    t_entrada_s=(Format-Number $r.Entrada.Tempo); e_entrada_j=(Format-Number $r.Entrada.Energia)
                    t_gaussiano_s=(Format-Number $r.Gaussiano.Tempo); e_gaussiano_j=(Format-Number $r.Gaussiano.Energia)
                    t_filtro_s=(Format-Number $r.Filtro.Tempo); e_filtro_j=(Format-Number $r.Filtro.Energia)
                    t_psnr_s=(Format-Number $r.Psnr.Tempo); e_psnr_j=(Format-Number $r.Psnr.Energia)
                    t_total_s=(Format-Number $r.TempoTotal); e_total_j=(Format-Number $r.EnergiaTotal)
                    t_externo_s=(Format-Number $r.TempoExterno); psnr_db=(Format-Number $r.PsnrB); psnr_gaussiano_db=(Format-Number $r.PsnrG)
                    t_calculo_s=(Format-Number $r.Calculo); t_comunicacao_s=(Format-Number $r.Comunicacao); desequilibrio_pct=(Format-Number $r.Desequilibrio)
                    pcm_status=$r.Status; horario=(Get-Date -Format o); log="execucoes/$logName"
                }
                $row | Export-Csv -LiteralPath $csv -NoTypeInformation -Encoding UTF8 -Append
                $feitas++
                Write-Host "[$feitas/$total] $img raio $raio rep $rep $cfg | filtro=$(Format-Number $r.Filtro.Tempo)s | energia=$(Format-Number $r.Filtro.Energia)J | PCM=$($r.Status)"
            }
        }
    }
}
Write-Host "Concluido: $csv"
Write-Host "Analise: python analisar_mpi.py `"$csv`""
