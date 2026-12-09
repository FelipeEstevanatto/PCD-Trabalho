# Filtro bilateral — Sequencial, OpenMP e MPI

Projeto desenvolvido para a disciplina de **Programação Concorrente e Distribuída (PCD)**, com o objetivo de comparar o desempenho e o consumo energético de três implementações do filtro bilateral em C: sequencial, paralela com OpenMP e paralela com MPI.

O filtro bilateral reduz o ruído de uma imagem preservando suas bordas, combinando a distância espacial entre pixels e a diferença entre suas intensidades. As três implementações utilizam a mesma definição do filtro, os mesmos parâmetros e a mesma semente para geração do ruído gaussiano, permitindo comparar o custo computacional das diferentes estratégias de execução.

## 1. Implementações

| Arquivo | Descrição |
| :--- | :--- |
| `bilateral_seq.c` | Versão sequencial, utilizada como referência de desempenho e energia. |
| `bilateral_omp.c` | Versão paralela em memória compartilhada, com divisão estática das linhas entre threads (`#pragma omp parallel for`). |
| `bilateral_mpi.c` | Versão paralela por processos, com distribuição de faixas da imagem e coleta dos resultados por MPI. |
| `bilateral_common.c` / `bilateral_common.h` | Funções compartilhadas: leitura e gravação de imagens PNM, ruído gaussiano, PSNR e cálculo do filtro. |
| `pcm_energy.dll` | Interface com o Intel PCM para medição de energia em joules. |

Na versão MPI, o processo de rank 0 lê a imagem, aplica o ruído e distribui faixas de linhas aos demais processos. Cada faixa contém linhas adicionais (*halos*), necessárias para calcular os pixels próximos às divisões. Os halos são empacotados em um buffer auxiliar antes do `MPI_Scatterv`. Cada processo filtra sua própria faixa, e o `MPI_Gatherv` reúne as linhas processadas no rank 0.

## 2. Requisitos e instalação (Windows)

- GCC de 64 bits, com suporte a OpenMP, instalado pelo [MSYS2](https://www.msys2.org/).
- Microsoft MPI (MS-MPI): runtime e biblioteca de desenvolvimento compatível com o GCC.
- Intel PCM: processador e ambiente compatíveis, driver e permissões necessárias para acessar os contadores de hardware. Manter `pcm_energy.dll` e as DLLs necessárias junto aos executáveis.
- Windows PowerShell 5.1 ou PowerShell 7.
- Python 3 e Matplotlib para geração de gráficos e tabelas.

Instale o runtime do Microsoft MPI pelo PowerShell:

```powershell
winget install Microsoft.msmpi
```

Reabra o terminal e verifique se `mpiexec` está disponível. No terminal MSYS2 correspondente ao GCC, instale **um** dos pacotes abaixo:

```bash
# MSYS2 MinGW64
pacman -S mingw-w64-x86_64-msmpi

# Alternativa: MSYS2 UCRT64
pacman -S mingw-w64-ucrt-x86_64-msmpi
```

Instale a dependência dos gráficos e tabelas:

```powershell
python -m pip install matplotlib
```

> Se o GCC não encontrar `mpi.h` ou `-lmsmpi`, verifique se o pacote MPI foi instalado no mesmo ambiente do compilador. No CMD, use `where gcc` para localizar o GCC. Se o PCM não inicializar, verifique o driver, a compatibilidade do processador e as permissões de execução (pode ser necessário abrir o PowerShell como administrador).

## 3. Compilação

Na raiz do projeto, utilizando o GCC do MSYS2:

```bash
gcc -O3 -o bilateral_seq.exe bilateral_seq.c -lm
gcc -O3 -fopenmp -o bilateral_omp.exe bilateral_omp.c -lm
gcc -O3 -o bilateral_mpi.exe bilateral_mpi.c -lmsmpi -lm
```

**Importante:** as três implementações já incluem `bilateral_common.c` diretamente. Não adicione esse arquivo novamente aos comandos de compilação, pois isso provoca definições duplicadas. A DLL do PCM é carregada dinamicamente e não precisa ser incluída na linha de compilação.

## 4. Execução individual

Exemplos em PowerShell, usando raio 3 e desvio padrão do ruído igual a 25:

```powershell
# Sequencial
.\bilateral_seq.exe 1 3 imagens/montanha_4k.ppm 25

# OpenMP com 4 threads
.\bilateral_omp.exe 4 3 imagens/montanha_4k.ppm 25

# MPI com 4 processos
mpiexec -n 4 .\bilateral_mpi.exe 3 imagens/montanha_4k.ppm 25
```

| Argumento | Significado |
| :--- | :--- |
| `1` (sequencial) | Argumento exigido pela interface atual; a execução continua sequencial. |
| `4` (OpenMP) | Número de threads. |
| `-n 4` (MPI) | Número de processos iniciados pelo `mpiexec`. |
| `3` | Raio do filtro, correspondente a uma janela de 7 × 7 pixels. |
| `imagens/montanha_4k.ppm` | Imagem de entrada (PPM ou PGM suportado). |
| `25` | Desvio padrão do ruído gaussiano; `0` desativa sua aplicação. |
| `--save` | Grava a imagem filtrada em `imagens/`. |
| `--validar` | Disponível no MPI; compara a saída com uma referência sequencial calculada em memória. |

Para testar o MPI sem depender de arquivos de imagem:

```powershell
mpiexec -n 2 .\bilateral_mpi.exe 3 --sintetica 200 150 25 --validar
```

A validação deve terminar com `-> OK` (erro máximo inferior a `1e-6`). O salvamento e a validação são feitos fora das quatro etapas instrumentadas; não são usados nas rodadas medidas. Na versão atual, sequencial e OpenMP gravam `imagens/saida_paralela.ppm` com `--save`, podendo sobrescrever um ao outro; o MPI grava `imagens/saida_mpi.ppm`.

## 5. Medição de tempo, energia e qualidade

As três versões medem as seguintes etapas:

| Etapa | Operação | Medições |
| :--- | :--- | :--- |
| Entrada | Leitura ou geração da imagem e cópia da referência original | Tempo (s), energia (J) |
| Ruído gaussiano | Aplicação de AWGN com semente fixa | Tempo (s), energia (J) |
| Filtro bilateral | Filtragem da imagem ruidosa | Tempo (s), energia (J) |
| PSNR | Comparação da imagem ruidosa e da filtrada com a original | Tempo (s), energia (J), PSNR (dB) |
| Total interno | Soma das quatro etapas | Tempo (s), energia (J) |

A energia é obtida pelos contadores de hardware disponibilizados pelo **Intel PCM**, e não por uma estimativa de tempo multiplicado pela quantidade de threads. Na implementação MPI, somente o rank 0 acessa esses contadores para evitar contabilização duplicada. Os processos são executados na mesma máquina; a medição pode incluir a atividade dos demais processos e do sistema nos domínios de hardware monitorados pela DLL.

**O filtro bilateral é a principal região de comparação.** No MPI, a sua medição inclui a preparação e distribuição dos dados, alocações locais, filtragem, coleta e sincronização final. O diagnóstico `comunicacao+espera` é calculado pela diferença entre o tempo do filtro e o maior tempo acumulado nos laços locais; inclui outros custos além da comunicação propriamente dita.

O tempo externo, medido pelo PowerShell, inclui o lançamento e encerramento do programa (e do `mpiexec`, no MPI). Não há medição externa de energia: o total em joules representa somente a soma das etapas instrumentadas, não todo o ciclo de vida do executável.

## 6. Protocolo experimental

O script [`run_mpi.ps1`](run_mpi.ps1) automatiza a comparação das três versões. As configurações padrão, também registradas nos [metadados dos resultados](resultados/metadados.json), são:

| Parâmetro | Configuração |
| :--- | :--- |
| Imagens | `montanha_4k.ppm` (4000 × 2250 RGB) e `montanha2_4k.ppm` (2048 × 1365 RGB) |
| Raios | 3, 5 e 7 (janelas 7 × 7, 11 × 11 e 15 × 15) |
| Threads OpenMP | 1, 2, 4, 8 e 16 |
| Processos MPI | 1, 2, 4, 8 e 16 |
| Repetições | 10 por configuração, imagem e raio |
| Ruído gaussiano | Desvio padrão 25 |
| Ordem | Aleatória por repetição, com semente 2026 para o sorteio |
| Validação e aquecimento | Realizados antes das respectivas rodadas, fora das amostras |

São **660 execuções medidas** na configuração padrão: 60 sequenciais, 300 OpenMP e 300 MPI, sem contar validação e aquecimento. A máquina registrada nos logs disponibilizava 4 núcleos físicos e 8 lógicos; portanto, 16 threads/processos representam uma configuração acima da capacidade lógica disponível naquele ambiente.

Para reduzir interferências, execute com o computador ligado à tomada, em condições de energia e carga semelhantes, evitando outros programas durante os testes.

```powershell
# Teste rápido com imagem sintética
.\run_mpi.ps1 -Rapido -Sintetica -Processos '1,2,4'

# Teste reduzido com imagem real
.\run_mpi.ps1 -Rapido

# Experimento completo
.\run_mpi.ps1

# Experimento personalizado
.\run_mpi.ps1 -Reps 10 -Raios '3,5,7' -Processos '1,2,4,8,16' -Imagens 'montanha_4k,montanha2_4k' -Sigma 25
```

A opção `-Affinity` acrescenta configurações MPI com afinidade de CPU. Por padrão, uma falha de medição do PCM interrompe a coleta; `-PermitirSemEnergia` permite continuar com os valores disponíveis, sem substituir energia ausente por zero. Caso a política de execução do Windows bloqueie o script, utilize `powershell -ExecutionPolicy Bypass -File .\run_mpi.ps1 -Rapido` para um teste.

Os novos experimentos criam uma pasta `logs_mpi_<data>/`, contendo o CSV bruto, os logs individuais e os metadados. Os scripts `run_experimento.ps1` e `run_experimento.sh` pertencem ao protocolo anterior; para reproduzir a comparação atual com PCM e MPI, utilize `run_mpi.ps1`.

## 7. Análise dos dados e geração de tabelas

O script [`analisar_mpi.py`](analisar_mpi.py) calcula estatísticas descritivas, intervalos de confiança de 95%, comparações pareadas e indicadores de desempenho e energia. Ele gera arquivos CSV, um relatório em texto e gráficos em PNG para cada combinação de imagem e raio.

A branch `quebra` já contém os resultados em `resultados/`. Para analisá-los novamente:

```powershell
python analisar_mpi.py resultados/resumo_mpi.csv
```

O script [`gerar_tabelas.py`](gerar_tabelas.py) gera uma tabela por imagem, com blocos OpenMP e MPI e subcolunas para os raios 3, 5 e 7 em cada indicador.

```powershell
# Tabelas da etapa do filtro bilateral (padrão)
python gerar_tabelas.py resultados/resumo_mpi.csv

# Tabelas do total das quatro etapas instrumentadas
python gerar_tabelas.py resultados/resumo_mpi.csv --etapa total
```

Também é possível selecionar `--etapa entrada`, `--etapa gaussiano` ou `--etapa psnr`. Para novas rodadas, substitua `resultados/resumo_mpi.csv` pelo caminho do CSV gerado em `logs_mpi_<data>/`.

### Indicadores

| Indicador | Definição |
| :--- | :--- |
| Tempo (s) | Média dos tempos medidos na região selecionada. |
| Energia (J) | Média da energia medida pelo PCM na região selecionada. |
| Potência (W) | Média de `E/T` calculado em cada execução. |
| Speedup | `T_seq / T_par`, utilizando os tempos médios. |
| Eficiência | `Speedup / p` (multiplicado por 100 nas tabelas em %). |
| Redução energética (%) | `100 × (1 − E_par / E_seq)`, utilizando as energias médias. |
| EDP (J·s) | Produto da energia pelo tempo; quanto menor, melhor a relação entre ambos. |
| PSNR (dB) | Relação sinal-ruído de pico, calculada em relação à imagem original; maior indica maior fidelidade segundo essa métrica. |

A referência sequencial é sempre selecionada para a mesma imagem, raio e sigma. O valor de `p` corresponde à quantidade de threads ou processos. Redução negativa significa aumento no consumo em relação ao sequencial. As tabelas usam somente a etapa selecionada; os gráficos do analisador também mostram comparações com o total e métricas por etapa.

## 8. Resultados disponíveis no repositório

| Arquivo / pasta | Conteúdo |
| :--- | :--- |
| [`resultados/resumo_mpi.csv`](resultados/resumo_mpi.csv) | Medições brutas por execução. |
| [`resultados/resumo_mpi_estatistico.csv`](resultados/resumo_mpi_estatistico.csv) | Estatísticas agregadas. |
| [`resultados/comparacoes_mpi.csv`](resultados/comparacoes_mpi.csv) | Comparações de desempenho e energia. |
| [`resultados/relatorio_mpi.txt`](resultados/relatorio_mpi.txt) | Relatório textual dos experimentos. |
| [`resultados/metadados.json`](resultados/metadados.json) | Configurações e hashes dos executáveis e da DLL utilizados. |
| [`resultados/execucoes/`](resultados/execucoes/) | Logs das execuções, aquecimento e validação. |
| [`resultados/graficos/`](resultados/graficos/) | Gráficos de tempo, energia, potência, speedup, eficiência, economia energética, EDP, PSNR e custo MPI. |
| [`resultados/tabelas/`](resultados/tabelas/) | Tabelas comparativas disponíveis (total instrumentado). |

Tabelas já disponibilizadas:

- [Montanha 4k — total](resultados/tabelas/tabela_montanha_4k_total_sigma25.png)
- [Montanha2 4k — total](resultados/tabelas/tabela_montanha2_4k_total_sigma25.png)

Para obter as tabelas específicas do filtro bilateral, execute `gerar_tabelas.py` sem `--etapa total`, conforme a seção anterior.

## 9. Origem do código e referências

Implementação da formulação de Tomasi e Manduchi, com estratégias de paralelização OpenMP e MPI. Não utiliza a implementação de filtragem do FFmpeg ou do OpenCV.

- Tomasi, C.; Manduchi, R. *Bilateral Filtering for Gray and Color Images*. ICCV, 1998, p. 839–846. [DOI: 10.1109/ICCV.1998.710815](https://doi.org/10.1109/ICCV.1998.710815).
- Chapman, B.; Jost, G.; van der Pas, R. *Using OpenMP*. MIT Press, 2007.
- Box, G. E. P.; Muller, M. E. *A Note on the Generation of Random Normal Deviates*. 1958. [DOI: 10.1214/aoms/1177706645](https://doi.org/10.1214/aoms/1177706645).
- Press, W. H. et al. *Numerical Recipes*. 3ª ed., Cambridge University Press, 2007 (gerador LCG).
- Gonzalez, R. C.; Woods, R. E. *Digital Image Processing*. 4ª ed., Pearson, 2018 (AWGN e PSNR).
- [Microsoft MPI](https://learn.microsoft.com/en-us/message-passing-interface/microsoft-mpi) e [Intel PCM](https://github.com/intel/pcm).
- Fotografia `montanha_4k`: Wikimedia Commons, CC0 1.0, conforme [`imagens/FONTE.txt`](imagens/FONTE.txt). A identificação desta fonte refere-se à primeira fotografia; o arquivo não documenta a origem da segunda imagem.

O arquivo [`resumo_experimento.md`](resumo_experimento.md) contém a documentação da etapa anterior do projeto.
