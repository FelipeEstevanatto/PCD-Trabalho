"""Analise do CSV do novo run_mpi.ps1. Python 3.9+.
Uso: python analisar_mpi.py logs_mpi_DATA/resumo_mpi.csv
Graficos: python -m pip install matplotlib (opcional, para PNG).
Sem graficos: python analisar_mpi.py ARQUIVO --sem-graficos
As estatisticas nao exigem scipy/pandas. Ausencias nao viram zero.
"""
import argparse
import csv
import math
import re
import statistics
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

def _betacf(a, b, x):
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 300):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) > tiny else tiny)
        c = 1.0 + aa / c
        c = c if abs(c) > tiny else tiny
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) > tiny else tiny)
        c = 1.0 + aa / c
        c = c if abs(c) > tiny else tiny
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-12:
            break
    return h


def _betai(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    front = math.exp(lbeta + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return front * _betacf(a, b, x) / a
    return 1.0 - front * _betacf(b, a, 1.0 - x) / b


def p_bicaudal(t, df):
    """P(|T| >= |t|) para t de Student com df graus de liberdade."""
    if df <= 0 or math.isnan(t):
        return float('nan')
    return _betai(df / 2.0, 0.5, df / (df + t * t))


@lru_cache(maxsize=None)
def t_critico(df, conf=0.95):
    """Quantil bicaudal da t de Student (bisseccao)."""
    alvo = 1.0 - conf
    lo, hi = 0.0, 1000.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if p_bicaudal(mid, df) > alvo:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def media(x):
    return sum(x) / len(x)


def dp(x):
    if len(x) < 2:
        return float('nan')
    m = media(x)
    return math.sqrt(sum((v - m) ** 2 for v in x) / (len(x) - 1))


def ic95(x):
    if len(x) < 2:
        return float('nan')
    return t_critico(len(x) - 1) * dp(x) / math.sqrt(len(x))


def welch(a, b):
    """(t, p, gl) do teste de Welch entre duas amostras."""
    if len(a) < 2 or len(b) < 2:
        return float('nan'), float('nan'), float('nan')
    va, vb = dp(a) ** 2 / len(a), dp(b) ** 2 / len(b)
    if va + vb == 0:
        return float('nan'), float('nan'), float('nan')
    t = (media(a) - media(b)) / math.sqrt(va + vb)
    gl = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    return t, p_bicaudal(t, gl), gl


# ------------------------------------------------------------------ esquema
ETAPAS = ('entrada', 'gaussiano', 'filtro', 'psnr', 'total')
ROTULOS = {'entrada':'Entrada', 'gaussiano':'Ruido gaussiano', 'filtro':'Filtro bilateral', 'psnr':'Calculo PSNR', 'total':'Total interno'}
METRICAS = [f'{p}_{e}_{u}' for e in ETAPAS for p,u in [('t','s'),('e','j'),('p','w')]] + [
    't_externo_s', 'psnr_db', 'psnr_gaussiano_db', 'ganho_psnr_db', 't_calculo_s',
    't_comunicacao_s', 'fracao_comunicacao_pct', 'desequilibrio_pct', 'edp_filtro_js', 'edp_total_js']
OBRIGATORIAS = {'imagem','raio','sigma','config','processos','repeticao','pcm_status',
    't_externo_s','psnr_db','psnr_gaussiano_db','t_calculo_s','t_comunicacao_s','desequilibrio_pct'} | {
    f'{p}_{e}_{u}' for e in ETAPAS for p,u in [('t','s'),('e','j')]}

def num(x):
    if x is None or str(x).strip() == '':
        return None
    v = float(x)
    if not math.isfinite(v):
        raise ValueError(f'Numero nao finito: {x}')
    return v

def ratio(a, b):
    return a / b if a is not None and b is not None and b > 0 else None

def ordem(cfg):
    if cfg == 'seq': return (0, 0)
    m = re.fullmatch(r'(omp|mpi|mpia)(\d+)', cfg)
    if not m: raise ValueError(f'Config desconhecida: {cfg}')
    return ({'omp':1,'mpi':2,'mpia':3}[m[1]], int(m[2]))

def ler(path):
    grupos = defaultdict(dict)
    with path.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        faltam = OBRIGATORIAS - set(reader.fieldnames or [])
        if faltam: raise ValueError('CSV incompatível. Faltam colunas: ' + ', '.join(sorted(faltam)))
        for n, r in enumerate(reader, 2):
            try:
                cfg = r['config']; tipo, p = ordem(cfg)
                np = int(r['processos']); rep = int(r['repeticao'])
                if np != (p if tipo else 1) or np < 1 or rep < 1: raise ValueError('processos/repeticao invalidos')
                k = (r['imagem'], int(r['raio']), float(r['sigma']), cfg)
                if rep in grupos[k]: raise ValueError('repeticao duplicada')
                d = {m:num(r.get(m)) for m in METRICAS}
                for e in ETAPAS:
                    t, energia = d[f't_{e}_s'], d[f'e_{e}_j']
                    if t is None or t < 0: raise ValueError(f'tempo ausente/negativo em {e}')
                    if energia is not None and energia < 0: raise ValueError(f'energia negativa em {e}')
                    d[f'p_{e}_w'] = ratio(energia,t)
                if d['t_externo_s'] is None or d['t_externo_s'] < 0: raise ValueError('tempo externo invalido')
                if d['psnr_db'] is None or d['psnr_gaussiano_db'] is None: raise ValueError('PSNR ausente')
                d['ganho_psnr_db'] = d['psnr_db'] - d['psnr_gaussiano_db']
                d['fracao_comunicacao_pct'] = ratio(d['t_comunicacao_s'], d['t_filtro_s'])
                if d['fracao_comunicacao_pct'] is not None: d['fracao_comunicacao_pct'] *= 100
                for e in ('filtro','total'):
                    en = d[f'e_{e}_j']; d[f'edp_{e}_js'] = en * d[f't_{e}_s'] if en is not None else None
                if abs(sum(d[f't_{e}_s'] for e in ETAPAS[:-1])-d['t_total_s']) > 0.0000041: raise ValueError('total de tempo inconsistente')
                energias = [d[f'e_{e}_j'] for e in ETAPAS[:-1]]
                if all(v is not None for v in energias):
                    if d['e_total_j'] is None or abs(sum(energias)-d['e_total_j']) > 0.0000041: raise ValueError('total de energia inconsistente')
                elif d['e_total_j'] is not None: raise ValueError('total de energia com etapa ausente')
                if (r['pcm_status'] == 'ok') != (d['e_total_j'] is not None): raise ValueError('pcm_status inconsistente')
                grupos[k][rep] = d
            except (ValueError, TypeError, KeyError) as exc:
                raise ValueError(f'Linha CSV {n}: {exc}') from exc
    if not grupos: raise ValueError('CSV vazio.')
    return grupos

def stats(x):
    x = [v for v in x if v is not None]
    n = len(x)
    if not n: return {'n':0,'media':None,'desvio':None,'ic95':None,'mediana':None,'min':None,'max':None}
    return {'n':n,'media':media(x),'desvio':dp(x) if n>1 else None,'ic95':ic95(x) if n>1 else None,
            'mediana':statistics.median(x),'min':min(x),'max':max(x)}

def pareado(a,b,metrica):
    """Razao media(A)/media(B), IC delta pareado, teste t pareado (exploratorio)."""
    pares = [(a[i][metrica],b[i][metrica]) for i in sorted(a.keys() & b.keys())
             if a[i][metrica] is not None and b[i][metrica] is not None]
    n = len(pares)
    if not n: return (0,None,None,None)
    x,y = zip(*pares); mx,my = media(x),media(y)
    r = ratio(mx,my); ci = p = None
    if n > 1:
        dif = [u-v for u,v in pares]; sd = dp(dif)
        if sd > 0: p = p_bicaudal(media(dif)/(sd/math.sqrt(n)), n-1)
        elif media(dif) == 0: p = 1.0
        # Com variancia zero e diferenca nao nula, o teste t nao e definido.
        if r is not None:
            resid = [u-r*v for u,v in pares]
            ci = t_critico(n-1)*dp(resid)/(math.sqrt(n)*my)
    return n,r,ci,p

def gravar(path, rows, cols):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        w=csv.DictWriter(f, fieldnames=cols); w.writeheader()
        for r in rows:
            w.writerow({k: (format(v,'.12g') if isinstance(v,float) and math.isfinite(v) else '' if isinstance(v,float) else v) for k,v in r.items()})

def fmt(x, casas=3):
    return '--' if x is None else f'{x:.{casas}f}'

def analisar(grupos, pasta):
    res = {}; longas=[]; comparacoes=[]; avisos=[]
    keys = sorted(grupos,key=lambda k:(*k[:3],ordem(k[3])))
    for k in keys:
        img,raio,sigma,cfg=k; g=grupos[k]
        base={'imagem':img,'raio':raio,'sigma':sigma,'config':cfg,'processos':ordem(cfg)[1] or 1}
        res[k]={}
        for m in METRICAS:
            st=stats([r[m] for r in g.values()]); res[k][m]=st
            longas.append({**base,'metrica':m,'n_execucoes':len(g),**st})
        if res[k]['e_total_j']['n'] < len(g): avisos.append(f'{k}: energia total faltante em {len(g)-res[k]["e_total_j"]["n"]}/{len(g)} execucoes.')
        seq=grupos.get((*k[:3],'seq'),{}); omp=grupos.get((*k[:3],f'omp{base["processos"]}'),{}) if cfg.startswith('mpi') else {}
        for m in ('t_filtro_s','t_total_s','t_externo_s','e_filtro_j','e_total_j','edp_filtro_js','edp_total_js'):
            n,r,ci,p=pareado(seq,g,m)
            n2,r2,ci2,p2=pareado(g,omp,m)
            comparacoes.append({**base,'metrica':m,'n_pares_seq':n,'seq_div_config':r,'ic95_razao_seq':ci,
                'speedup':r if m.startswith('t_') else None,
                'eficiencia':r/base['processos'] if r is not None and m.startswith('t_') else None,
                'reducao_energia_pct':100*(1-1/r) if m.startswith('e_') and r is not None and r>0 else None,
                'p_t_pareado_vs_seq':p if cfg!='seq' else None,'n_pares_omp':n2,'mpi_div_omp':r2,
                'ic95_razao_mpi_omp':ci2,'p_t_pareado_vs_omp':p2})
        if not seq: avisos.append(f'{k}: sem referencia sequencial.')
        for rep in sorted(g.keys() & seq.keys()):
            for m in ('psnr_db','psnr_gaussiano_db'):
                if abs(g[rep][m]-seq[rep][m])>0.0100001:
                    avisos.append(f'{k}, rep {rep}: {m} diverge do seq ({g[rep][m]} vs {seq[rep][m]} dB).')
    gravar(pasta/'resumo_mpi_estatistico.csv',longas,list(longas[0]))
    gravar(pasta/'comparacoes_mpi.csv',comparacoes,list(comparacoes[0]))
    linhas=[]
    for k in keys:
        s=res[k]; txt=f'{k[0]} | raio={k[1]} | sigma={k[2]:g} | {k[3]:7} | n={len(grupos[k])} | filtro={fmt(s["t_filtro_s"]["media"])} s | E filtro={fmt(s["e_filtro_j"]["media"])} J | total={fmt(s["t_total_s"]["media"])} s | E total={fmt(s["e_total_j"]["media"])} J | PSNR={fmt(s["psnr_db"]["media"],2)} dB'
        print(txt); linhas.append(txt)
    # Detecta rodadas interrompidas a partir do metadado do executor, se disponivel.
    meta=pasta/'metadados.json'
    if meta.exists():
        import json
        try:
            md=json.loads(meta.read_text(encoding='utf-8-sig'))
            for i in md['imagens']:
                for r in md['raios']:
                    for c in md['configs']:
                        k=(i,int(r),float(md['sigma']),c)
                        faltam=set(range(1,int(md['repeticoes'])+1))-grupos.get(k,{}).keys()
                        if faltam: avisos.append(f'{k}: {len(faltam)} repeticoes planejadas ausentes.')
        except (ValueError,KeyError,TypeError) as exc: avisos.append(f'Metadados nao interpretados: {exc}')
    notas=['Total interno = soma das 4 etapas instrumentadas; externo = duracao do comando, incluindo inicializacao e finalizacao.',
        'Energia total nao inclui as partes nao instrumentadas. Potencia = energia/tempo por execucao; EDP = energia x tempo.',
        'PSNR: imagem ruidosa vs original, imagem filtrada vs original. Valores impressos com 2 casas decimais.',
        'IC95: semi-amplitude t de Student; ausente se n<2. Razoes: medias de repeticoes pareadas, IC aproximado delta.',
        'Testes t pareados exploratorios, sem correcao por comparacoes multiplas. Nao interpretar p como prova de igualdade.',
        'Comunicacao+espera inclui alocacao, empacotamento e demais custos fora do kernel local, nao apenas rede.',
        'Valores ausentes nao sao zero. Barras de energia podem ter n diferente das barras de tempo; consultar CSV.',
        'As quatro etapas medem energia PCM dos dominios expostos pela DLL, nao necessariamente consumo da tomada.']
    (pasta/'relatorio_mpi.txt').write_text('\n'.join(notas+['','RESULTADOS']+linhas+['','AVISOS']+(avisos or ['Nenhum aviso detectado.']))+'\n',encoding='utf-8')
    for a in avisos: print('AVISO:',a)
    return res, comparacoes

# ---------------------------------------------------------------- graficos

def graficos(res, comps, pasta):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out=pasta/'graficos'; out.mkdir(exist_ok=True)
    cidx={(r['imagem'],r['raio'],r['sigma'],r['config'],r['metrica']):r for r in comps}
    cenarios=sorted({k[:3] for k in res})
    for i,cen in enumerate(cenarios,1):
        img,raio,sigma=cen; keys=sorted([k for k in res if k[:3]==cen],key=lambda k:ordem(k[3]))
        labels=[k[3] for k in keys]; x=list(range(len(keys)))
        title=f'{img} | raio {raio} | sigma {sigma:g}'
        prefix=f'{i:02d}_'+re.sub(r'[^\w.-]+','_',img)+f'_r{raio}_sigma{sigma:g}'
        def save(fig,ax,nome,ylabel,heading):
            ax.set_title(heading+'\n'+title); ax.set_ylabel(ylabel); ax.set_xticks(x,labels,rotation=40,ha='right'); ax.grid(axis='y',alpha=.25)
            fig.tight_layout(); fig.savefig(out/f'{prefix}_{nome}.png',dpi=180); plt.close(fig)
        def plot_series(series,nome,ylabel,heading,reference=None):
            # grouped bars with mean and 95% CI; missing values left blank
            fig,ax=plt.subplots(figsize=(max(9,len(keys)*.7),5.5)); width=.82/len(series); anydata=False
            for j,(label,getter) in enumerate(series):
                xx=[]; yy=[]; ee=[]; missing=[]
                for z,k in enumerate(keys):
                    val,err=getter(k); px=z+(j-(len(series)-1)/2)*width
                    if val is not None: xx.append(px); yy.append(val); ee.append(err if err is not None else 0); anydata=True
                    else: missing.append(px)
                if xx: ax.bar(xx,yy,width=width*.92,yerr=ee,capsize=2,label=label)
                for px in missing: ax.text(px,.015,'N/D',transform=ax.get_xaxis_transform(),ha='center',va='bottom',rotation=90,fontsize=7)
            if not anydata: plt.close(fig); return
            if reference is not None: ax.axhline(reference,linestyle='--',color='gray',linewidth=1)
            if len(series)>1: ax.legend(fontsize=8)
            save(fig,ax,nome,ylabel,heading)
        def metric(m): return lambda k:(res[k][m]['media'],res[k][m]['ic95'])
        def comparison(m,field,errfield=None):
            def get(k):
                r=cidx[(*k,m)]; return r[field],r[errfield] if errfield else None
            return get
        for p,u,unit,nome in [('t','s','Tempo (s)','tempo'),('e','j','Energia (J)','energia')]:
            plot_series([(ROTULOS[e],metric(f'{p}_{e}_{u}')) for e in ETAPAS[:-1]],nome+'_etapas',unit,nome.title()+' por etapa (media e IC95%)')
            plot_series([(ROTULOS[e],metric(f'{p}_{e}_{u}')) for e in ('filtro','total')],nome+'_filtro_total',unit,nome.title()+' do filtro e total interno')
        plot_series([('Total interno',metric('t_total_s')),('Comando completo',metric('t_externo_s'))],'tempo_externo','Tempo (s)','Tempo interno x externo')
        plot_series([('Ruidosa',metric('psnr_gaussiano_db')),('Filtrada',metric('psnr_db'))],'psnr','PSNR (dB)','Qualidade da imagem')
        plot_series([('Filtro',comparison('t_filtro_s','speedup','ic95_razao_seq')),('Total',comparison('t_total_s','speedup','ic95_razao_seq'))],'speedup','Speedup (x)','Speedup sobre sequencial',1)
        plot_series([('Filtro',comparison('t_filtro_s','eficiencia')),('Total',comparison('t_total_s','eficiencia'))],'eficiencia','Speedup / trabalhadores','Eficiencia paralela',1)
        plot_series([('Filtro',metric('p_filtro_w')),('Total',metric('p_total_w'))],'potencia','Potencia media (W)','Potencia media PCM')
        plot_series([('Filtro',comparison('e_filtro_j','reducao_energia_pct')),('Total',comparison('e_total_j','reducao_energia_pct'))],'economia','Reducao (%)','Economia de energia vs sequencial',0)
        plot_series([('Calculo max.',metric('t_calculo_s')),('Comunicacao e outros custos',metric('t_comunicacao_s'))],'comunicacao','Tempo (s)','Componentes do filtro MPI')
        plot_series([('Filtro',metric('edp_filtro_js')),('Total',metric('edp_total_js'))],'edp','Energia x tempo (J.s)','Energy-delay product (menor e melhor)')
    print('Graficos:',out)

def main():
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('csv',type=Path); ap.add_argument('--sem-graficos',action='store_true'); args=ap.parse_args()
    try:
        grupos=ler(args.csv); res,comps=analisar(grupos,args.csv.resolve().parent)
    except (OSError,ValueError) as exc: ap.exit(1,f'Erro: {exc}\n')
    if not args.sem_graficos:
        try: graficos(res,comps,args.csv.resolve().parent)
        except ImportError: print('Matplotlib nao instalado. CSVs gerados. Para graficos: python -m pip install matplotlib')
    print('Arquivos: resumo_mpi_estatistico.csv, comparacoes_mpi.csv, relatorio_mpi.txt')

if __name__=='__main__':
    main()
