"""Gera uma tabela PNG por imagem a partir do resumo_mpi.csv.

Uso: python gerar_tabelas.py logs_mpi_DATA/resumo_mpi.csv
Dependencia: python -m pip install matplotlib
Por padrao, usa as medicoes do filtro bilateral; --etapa total usa as
quatro etapas instrumentadas. Dados ausentes aparecem como travessao.
"""
import argparse
import csv
import math
import re
import statistics
from collections import defaultdict
from pathlib import Path

RAIOS = (3, 5, 7)
PROCESSOS = (1, 2, 4, 8, 16)
IMAGENS = ('montanha_4k', 'montanha2_4k')


def numero(valor):
    """Ausencia, NaN, infinito e sentinela negativa nao sao medicoes."""
    if valor is None or not str(valor).strip():
        return None
    v = float(valor)
    return v if math.isfinite(v) and v >= 0 else None


def nome_imagem(s):
    return Path(s.replace('\\', '/')).stem.casefold()


def ler(arquivo, etapa):
    grupos = defaultdict(dict)
    tcol, ecol = f't_{etapa}_s', f'e_{etapa}_j'
    obrigatorias = {'imagem', 'raio', 'sigma', 'config', 'processos', 'repeticao', tcol, ecol}
    with arquivo.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        faltam = obrigatorias - set(reader.fieldnames or [])
        if faltam:
            raise ValueError('Use o resumo_mpi.csv bruto do run_mpi.ps1. Colunas ausentes: ' + ', '.join(sorted(faltam)))
        for linha, r in enumerate(reader, 2):
            try:
                img = nome_imagem(r['imagem'])
                raio, sigma = int(r['raio']), float(r['sigma'])
                cfg = r['config'].strip().lower()
                p, rep = int(r['processos']), int(r['repeticao'])
                if cfg != 'seq' and not re.fullmatch(r'(omp|mpi|mpia)\d+', cfg):
                    raise ValueError(f'configuracao desconhecida: {cfg}')
                if (cfg == 'seq' and p != 1) or (cfg != 'seq' and int(re.search(r'\d+$', cfg)[0]) != p):
                    raise ValueError('numero de processos incompativel com config')
                if p < 1 or rep < 1 or raio < 1 or not math.isfinite(sigma) or sigma < 0:
                    raise ValueError('identificacao invalida')
                k = (img, sigma, raio, cfg)
                if rep in grupos[k]:
                    raise ValueError(f'repeticao duplicada: {k}, {rep}')
                grupos[k][rep] = (numero(r[tcol]), numero(r[ecol]))
            except (ValueError, TypeError, KeyError) as exc:
                raise ValueError(f'Linha {linha}: {exc}') from exc
    if not grupos:
        raise ValueError('CSV sem dados.')
    return grupos


def media(xs):
    validos = [x for x in xs if x is not None]
    return statistics.mean(validos) if validos else None


def razao_pareada(seq, grupo, indice, inverter=False):
    """Razao das medias sobre repeticoes validas comuns, como analisar_mpi.py."""
    pares = [(seq[i][indice], grupo[i][indice]) for i in seq.keys() & grupo.keys()
             if seq[i][indice] is not None and grupo[i][indice] is not None]
    if not pares:
        return None
    a, b = zip(*pares)
    a, b = statistics.mean(a), statistics.mean(b)
    num, den = (b, a) if inverter else (a, b)
    return num / den if den > 0 else None


def metricas(grupo, seq, p):
    t = media([v[0] for v in grupo.values()])
    e = media([v[1] for v in grupo.values()])
    pot = media([en / te for te, en in grupo.values() if te is not None and te > 0 and en is not None])
    sp = razao_pareada(seq, grupo, 0)
    efic = 100 * sp / p if sp is not None else None
    razao_e = razao_pareada(seq, grupo, 1, inverter=True)
    reducao = 100 * (1 - razao_e) if razao_e is not None else None
    return t, e, pot, sp, efic, reducao


def fmt(v, casas=2):
    if v is None:
        return '—'
    if v != 0 and abs(v) < 10 ** (-casas):
        return f'{v:.2e}'.replace('.', ',')
    return f'{v:.{casas}f}'.replace('.', ',')


def desenhar(grupos, imagem, sigma, etapa, destino):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    titulo = {'montanha_4k': 'Montanha_4k', 'montanha2_4k': 'Montanha2_4k'}.get(imagem, imagem)
    nome_etapa = {'filtro':'Filtro bilateral', 'total':'Total das quatro etapas instrumentadas', 'entrada':'Entrada da imagem', 'gaussiano':'Ruído gaussiano', 'psnr':'Cálculo do PSNR'}[etapa]
    # 19 colunas: P e seis grupos de tres colunas (raios 3, 5 e 7).
    indicadores = ('Tempo (s)', 'Energia (J)', 'Potência (W)',
                   'Speedup (×)', 'Eficiência (%)', 'Redução (%)')
    larguras = [1.15] + [1.08] * (len(indicadores) * len(RAIOS))
    ncol = len(larguras)
    x = [0.0]
    for w in larguras:
        x.append(x[-1] + w)
    W, H = x[-1], 9.4
    fig, ax = plt.subplots(figsize=(21.5, 9.2), dpi=240)
    fig.patch.set_facecolor('white')
    ax.set_xlim(-.12, W+.12)
    ax.set_ylim(H, 0)
    ax.axis('off')
    fig.subplots_adjust(left=.025, right=.975, top=.98, bottom=.025)
    navy, blue, teal = '#19334A', '#285D91', '#187A78'
    ink, muted, grid = '#192D3E', '#536579', '#D8E1E9'

    def celula(c0, c1, y, h, texto='', fundo='white', cor=ink, negrito=False, fs=10, linha=grid):
        ax.add_patch(Rectangle((x[c0], y), x[c1]-x[c0], h, facecolor=fundo, edgecolor=linha, linewidth=.7))
        ax.text((x[c0]+x[c1])/2, y+h/2, texto, ha='center', va='center', color=cor,
                fontsize=fs, fontweight='bold' if negrito else 'normal', linespacing=1.35)

    ax.text(0, .12, titulo, fontsize=23, weight='bold', color=navy, va='top')
    ax.text(0, .49, f'{nome_etapa}  •  médias das repetições  •  σ = {sigma:g}', fontsize=12, color=muted, va='top')
    ax.text(0, .83, 'Referência sequencial (raios 3 / 5 / 7):', fontsize=10, weight='bold', color=ink, va='top')
    ref = [grupos.get((imagem, sigma, r, 'seq'), {}) for r in RAIOS]
    ts = [fmt(media([v[0] for v in g.values()]), 3) for g in ref]
    es = [fmt(media([v[1] for v in g.values()]), 3) for g in ref]
    ax.text(4.45, .83, 'Tempo (s): ' + ' / '.join(ts) + '     |     Energia (J): ' + ' / '.join(es), fontsize=10, color=muted, va='top')
    y = 1.18
    ausentes = []
    for prefixo, titulo_secao, rotulo, cor in [('omp','OpenMP','Threads',blue), ('mpi','MPI','Processos',teal)]:
        celula(0,ncol,y,.37,titulo_secao,cor,'white',True,13,cor); y += .37
        celula(0,1,y,.66,rotulo,'#E9EFF5',ink,True,10)
        # Cada indicador tem um cabecalho agrupado e tres subcolunas.
        for i, label in enumerate(indicadores):
            inicio = 1 + i * len(RAIOS)
            celula(inicio,inicio+len(RAIOS),y,.32,label,'#E9EFF5',ink,True,11)
            for j, r in enumerate(RAIOS):
                c = inicio + j
                celula(c,c+1,y+.32,.34,f'Raio {r}','#F1F5F9',ink,True,9)
        y += .66
        for j,p in enumerate(PROCESSOS):
            fundo = 'white' if j%2==0 else '#F5F8FB'
            altura = .48
            celula(0,1,y,altura,str(p),'#E9EFF5',ink,True,11)
            ms=[]
            for r in RAIOS:
                g=grupos.get((imagem,sigma,r,f'{prefixo}{p}'),{})
                seq=grupos.get((imagem,sigma,r,'seq'),{})
                m=metricas(g,seq,p); ms.append(m)
                if any(v is None for v in m):
                    ausentes.append(f'{prefixo}{p}, raio {r}')
            for i in range(len(indicadores)):
                for j,m in enumerate(ms):
                    c = 1 + i * len(RAIOS) + j
                    celula(c,c+1,y,altura,fmt(m[i],3 if i<2 else 2),fundo,fs=10)
            y += altura
        y += .16
    notas = [
        'Potência = média de E/T por execução. Speedup = média(Tseq) / média(Tpar); eficiência = 100 × speedup/P.',
        'Redução = 100 × (1 − média(Epar)/média(Eseq)); valores negativos indicam aumento de consumo.',
        'Speedup e redução usam apenas repetições válidas comuns ao sequencial e à configuração, no mesmo raio e σ.',
        '— = medição ou referência indisponível. MPI sem afinidade; configurações mpia não são incluídas.'
    ]
    for i,nota in enumerate(notas):
        ax.text(0,y+.03+i*.19,nota,fontsize=8.4,color=muted,va='top')
    fig.savefig(destino, dpi=240, facecolor='white', bbox_inches='tight', pad_inches=.18)
    plt.close(fig)
    if ausentes:
        print(f'Aviso: {titulo}: {len(ausentes)} combinacoes com dados ou referencias ausentes (— na tabela).')
    print(f'Gerado: {destino}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('csv', type=Path, help='resumo_mpi.csv ou pasta de logs que o contem')
    ap.add_argument('--etapa', choices=('filtro','total','entrada','gaussiano','psnr'), default='filtro',
                    help='etapa para tempo/energia e indicadores (padrao: filtro)')
    ap.add_argument('--sigma', type=float, help='seleciona sigma se houver mais de um no CSV')
    ap.add_argument('--saida', type=Path, help='pasta de saida (padrao: tabelas, junto ao CSV)')
    ap.add_argument('--imagens', nargs='+', default=IMAGENS, help='nomes das imagens, sem extensao')
    args=ap.parse_args()
    arquivo = args.csv / 'resumo_mpi.csv' if args.csv.is_dir() else args.csv
    imagens = list(dict.fromkeys(nome_imagem(s) for s in args.imagens))
    try:
        grupos=ler(arquivo,args.etapa)
        sigmas=sorted({k[1] for k in grupos if k[0] in imagens and k[2] in RAIOS})
        if not sigmas:
            raise ValueError('Nenhuma imagem solicitada com raio 3, 5 ou 7 no CSV. Disponiveis: '+', '.join(sorted({k[0] for k in grupos})))
        if args.sigma is None and len(sigmas)>1:
            raise ValueError('Mais de um sigma encontrado. Use --sigma. Opcoes: '+', '.join(map(str,sigmas)))
        sigma=args.sigma if args.sigma is not None else sigmas[0]
        if sigma not in sigmas:
            raise ValueError(f'Sigma {sigma} nao encontrado nas imagens solicitadas.')
        pasta=args.saida or arquivo.parent/'tabelas'
        pasta.mkdir(parents=True,exist_ok=True)
        for imagem in imagens:
            if not any(k[0]==imagem and k[1]==sigma and k[2] in RAIOS for k in grupos):
                print(f'Aviso: {imagem} nao encontrada para sigma {sigma}; tabela sem medicoes.')
            seguro=re.sub(r'[^\w.-]+','_',imagem)
            desenhar(grupos,imagem,sigma,args.etapa,pasta/f'tabela_{seguro}_{args.etapa}_sigma{sigma:g}.png')
    except (OSError, ValueError, ImportError) as exc:
        ap.exit(1,f'Erro: {exc}\nSe faltar matplotlib: python -m pip install matplotlib\n')


if __name__=='__main__':
    main()
