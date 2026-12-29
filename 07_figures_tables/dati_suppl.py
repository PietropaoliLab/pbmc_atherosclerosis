# Additional file 2: tabelle complete, intestazioni in inglese
import pandas as pd, numpy as np
from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Font,PatternFill,Alignment
from openpyxl.utils import get_column_letter as L
B='../02_validation/tabelle/'; X='../01_upstream/'
ST=['GSE27034','GSE250283','GSE23746','GSE282042','GSE229044']
def ren(c): return (c.replace('_inf','_CI95_low').replace('_sup','_CI95_high').replace('random_','Random ').replace('common_','Common ').replace('HK_','HK ').replace('bayes_','Bayes ').replace('PI_','Prediction ').replace('SMD_','SMD ').replace('_',' ').replace('k ','k '))
S=[]
def add(n,desc,d): S.append((n,desc,d.reset_index(drop=True)))
sc={'tutti':'all samples','accorpati':'donors averaged','escluso':'GSE282042 excluded'}; lv={'tutti':'All','donne':'Women','uomini':'Men'}
col=['gene','k','random_SMD','random_inf','random_sup','random_p','random_FDR','common_SMD','common_inf','common_sup','common_p','common_FDR','HK_inf','HK_sup','HK_p','HK_FDR','PI_inf','PI_sup','tau2','I2','bayes_SMD','bayes_inf','bayes_sup','bayes_BF10']
nm={'gene':'Gene','k':'Studies','tau2':'Tau2','I2':'I2 (%)'}
for l in ('tutti','donne','uomini'):
    d=pd.read_csv(f'{B}02_geni_scenari_{l}.csv.gz'); m=d[d.scenario=='tutti'].sort_values('random_p'); c=col+[x for x in ['SMD_'+s for s in ST] if x in m]
    add(f'Genes {lv[l]}',f'Patients vs controls, {lv[l].lower()} samples: every gene, all models. Main analysis.',m[c].rename(columns=lambda x:nm.get(x,ren(x))))
    if l=='tutti':
        a=d[d.scenario!='tutti'][['gene','scenario','random_SMD','random_inf','random_sup','random_p','random_FDR','common_FDR','HK_FDR']]; w=[a[a.scenario==s].drop(columns='scenario').set_index('gene').add_prefix(sc[s]+' | ') for s in ('accorpati','escluso')]; add('Genes sensitivity','Patients vs controls, all samples: GSE282042 with donors averaged, or excluded.',w[0].join(w[1],how='outer').reset_index().rename(columns=lambda x:'Gene' if x=='gene' else ren(x)))
i=pd.read_csv(B+'04_geni_corretti_immediati.csv.gz').sort_values('random_p'); add('Genes adj early genes','Patients vs controls, adjusted for the early gene score. Exploratory.',i[['gene','k','random_SMD','random_inf','random_sup','random_p','random_FDR']].rename(columns=lambda x:nm.get(x,ren(x))))
v=pd.read_csv(B+'03_vie_scenari.csv.gz'); ca=['via','racc','k','random_SMD','random_inf','random_sup','random_p','random_FDR','common_SMD','common_p','common_FDR']; vn={'via':'Pathway','racc':'Collection','k':'Studies'}
for l in ('tutti','uomini'): d=v[(v.livello==l)&(v.modello=='principale')].sort_values('random_p'); add(f'Pathways {lv[l]}',f'Patients vs controls, {lv[l].lower()} samples: 5,243 pathways, permutation P, one FDR.',d[ca+['SMD_'+s for s in ST if d['SMD_'+s].notna().any()]].rename(columns=lambda x:vn.get(x,ren(x))))
d=pd.read_csv(B+'01_vie_donne.csv').sort_values('random_p'); cw=[c for c in ca if c in d]; add('Pathways Women','Patients vs controls, women: pathways, permutation P, one FDR.',d[cw].rename(columns=lambda x:vn.get(x,ren(x))))
def fm(s,n,desc):
    d=pd.read_excel(X+'PBMC_metaanalisi_FvsM.xlsx',s); d=d.rename(columns={'gene':'Gene','n_studi':'Studies','IC95_inf':'CI95 low','IC95_sup':'CI95 high','p_cruda':'P','p_eterogeneita':'P heterogeneity','cromosoma':'Chromosome','I2':'I2 (%)','differenza_SMD_malati_meno_controlli':'Difference in SMD, patients minus controls'}); d=d.drop(columns=[c for c in d if c in('direzione','entrez') or c.startswith('p_GSE')]); add(n,desc,d.rename(columns=lambda c:c.replace('SMD_','SMD ')))
fm('Malati_random','FvsM patients','Women vs men among patients, random effects. SMD > 0, higher in women.'); fm('Controlli_random','FvsM controls','Women vs men among controls, random effects.'); fm('Mal_vs_Contr_random','FvsM interaction','Difference of the F vs M SMD between patients and controls.')
t=pd.read_csv(B+'05_validazione_tutti_i_geni.csv.gz'); t['gene']=t.gene.replace({'PUNTEGGIO_FERRO':'Iron score','PUNTEGGIO_IMMEDIATI':'Early gene score'}); en={'gene':'Gene','inf':'CI95 low','sup':'CI95 high','t':'t','p':'P','log2FC':'log2FC','FDR_genoma':'FDR genome-wide','FDR':'FDR genome-wide','FDR_12':'FDR over 12 genes','BF10':'Bayes factor'}
for ds in ('MESA','GSE90074','GSE113079'): add(ds,f'External validation in {ds}: every gene, and the two scores.',t[t.dataset==ds].sort_values('p')[['gene','SMD','inf','sup','t','p','log2FC','FDR_genoma','FDR_12']].rename(columns=en))
s=pd.read_csv(B+'05_validazione_secondarie.csv'); an={'MESA placca, aggiustata per contaminazione':'MESA, plaque vs none, adjusted for contamination','MESA punteggio di placca (per DS)':'MESA, plaque score, per SD','MESA log(CAC+1) (per DS)':'MESA, log(CAC+1), per SD','GSE90074 classe 0-4 (per DS)':'GSE90074, severity class 0-4, per SD'}
s['analisi']=s.analisi.map(an); assert s.analisi.notna().all(); s['gene']=s.gene.replace({'PUNTEGGIO_FERRO':'Iron score','PUNTEGGIO_IMMEDIATI':'Early gene score'}); add('External secondary','Secondary external analyses: 12 genes, two scores, ARID5B and PDLIM7.',s[['analisi','gene','SMD','inf','sup','t','p','log2FC','FDR_12']].rename(columns={**en,'analisi':'Analysis'}))
d=pd.read_csv(B+'05_MESA_FvsM.csv.gz'); w=[d[d.placca==k][['gene','SMD','inf','sup','p','log2FC','FDR']].rename(columns=en).set_index('Gene').add_prefix(p) for k,p in ((1,'Plaque | '),(0,'No plaque | '))]; add('MESA FvsM','Women vs men in MESA, autosomal genes, with and without plaque.',w[0].join(w[1]).reset_index())
d=pd.read_csv(B+'05_MESA_interazione.csv.gz'); d['gene']=d.gene.replace({'PUNTEGGIO_FERRO':'Iron score','PUNTEGGIO_IMMEDIATI':'Early gene score'}); add('MESA interaction','Plaque-by-sex interaction in MESA, 1,071 participants.',d.sort_values('p')[['gene','SMD','inf','sup','p','FDR_genoma']].rename(columns=en))
g=pd.read_csv(B+'13_geni_tutti_i_confronti.csv.gz'); g['gene']=g.gene.replace({'PUNTEGGIO_FERRO':'Iron score','PUNTEGGIO_IMMEDIATI':'Early gene score'}); cn=[('Placca vs senza | tutti','Plaque vs none, all'),('Placca vs senza | donne','Plaque vs none, women'),('Placca vs senza | uomini','Plaque vs none, men'),('F vs M | con placca','F vs M, plaque'),('F vs M | senza placca','F vs M, no plaque'),('Interazione placca x sesso','Interaction')]
w=None
for a,b in cn:
    q=g[g.confronto==a][['gene','SMD','inf','sup','p','log2FC','FDR','BF10']].rename(columns=en).set_index('Gene').add_prefix(b+' | '); w=q if w is None else w.join(q,how='outer')
add('Matched pairs genes','244 matched MESA pairs, autosomal genes. Exploratory.',w.reset_index())
p=pd.read_csv(B+'13_vie.csv.gz'); w=None
for a,b in cn[:5]:
    q=p[p.confronto==a][['via','SMD','inf','sup','p','FDR']].rename(columns={**en,'via':'Pathway','FDR':'FDR'}).set_index('Pathway').add_prefix(b+' | '); w=q if w is None else w.join(q,how='outer')
add('Matched pairs pathways','244 matched MESA pairs, pathways, permutation P. Exploratory.',w.reset_index())
S=[x for x in S if x[0]!='Genes adj early genes']
hf=Font(name='Arial',size=10,bold=True); bf=Font(name='Arial',size=10); fl=PatternFill('solid',fgColor='D9E2EC')
def cell(ws,v,h=False,wr=False):
    c=WriteOnlyCell(ws,value=v); c.font=hf if h else bf
    if h: c.fill=fl; c.alignment=Alignment(wrap_text=True,vertical='top')
    if wr: c.alignment=Alignment(wrap_text=True,vertical='top')
    return c
F5='../04_sex_replication/tabelle/'; F6='../05_composition_methylation/tabelle/'; F7='../06_coronary_calcium/tabelle/'; N=[]
def ad(n,de,d): N.append((n,de,d.reset_index(drop=True)))
E1={'gene':'Gene','inf':'CI95 low','sup':'CI95 high','p':'P','log2FC':'log2FC','FDR':'FDR'}
g=pd.read_csv('tabelle/geni_200.csv').sort_values('mn',ascending=False)
ad('Replicated genes','The 200 autosomal genes replicated in ImmVar. SMD > 0, higher in women. Adjusted, adjusted for cell fractions. CpG, methylation site best linked to expression in MESA. Coherent, linked, different by sex and in the expected direction.',pd.DataFrame({'Gene':g.gene,'MESA SMD':g.mesa,'MESA CI95 low':g.m_inf,'MESA CI95 high':g.m_sup,'MESA log2FC':g.log2FC,'MESA FDR':g.m_FDR,'ImmVar SMD':g.SMD,'ImmVar CI95 low':g.inf,'ImmVar CI95 high':g['sup'],'ImmVar FDR (signature)':g.FDR_firma,'MESA SMD adjusted':g.MESA_frazioni,'ImmVar SMD adjusted':g.ImmVar_frazioni,'FDR < 0.05 in both after adjustment':g.resta.map({True:'yes',False:'no'}),'Specific to cell type':g.specifico_di,'CpG':g.CpG,'r women':g.r_F,'r men':g.r_M,'Methylation SMD':g.dM,'Coherent CpG':g.successo.map({True:'yes',False:'no'}),'Share accounted for':g.quota_spiegata}))
m=pd.read_csv(F5+'01_MESA_FvsM.csv').sort_values('p'); ad('MESA women vs men','Women vs men in MESA monocytes, 18,272 autosomal genes, adjusted for age and plaque. The signature is FDR < 0.05.',m[['gene','SMD','inf','sup','p','log2FC','FDR']].rename(columns=E1))
c=pd.read_csv(F5+'01_geni_coorti.csv.gz'); c=c.dropna(subset=['mesa'])
for n in ('ImmVar','GSE90074','GSE250283','GSE27034'):
    q=c[c.coorte==n].sort_values('p'); ad(f'{n} women vs men',f'Women vs men in {n}: autosomal genes shared with MESA. Signature, FDR < 0.05 in MESA.',pd.DataFrame({'Gene':q.gene,'SMD':q.SMD,'CI95 low':q.inf,'CI95 high':q['sup'],'P':q.p,'FDR all genes':q.FDR_genoma,'Signature':q.firma.map({True:'yes',False:'no'}),'FDR signature genes':q.FDR_firma,'MESA SMD':q.mesa}))
h=pd.read_csv(F5+'01_hallmark.csv'); h=h[h.coorte.isin(['MESA','ImmVar'])]; h2=pd.read_csv(F6+'01_hallmark_corrette.csv').rename(columns={'gene':'via'}); h2=h2[h2.correzione=='frazioni']
ad('Hallmark women vs men','50 Hallmark pathways, women vs men, not adjusted and adjusted for cell fractions. FDR over 50 pathways.',pd.concat([h.assign(M='not adjusted',FDR=h.FDR_50),h2.assign(M='adjusted for cell fractions')])[['via','coorte','M','SMD','inf','sup','p','FDR']].rename(columns={**E1,'via':'Pathway','coorte':'Cohort','M':'Model'}))
q=pd.read_csv(F6+'01b_vie_controllo.csv'); ad('Hallmark sex control','ImmVar pathways adjusted for cell fractions, against 1,000 repeats with permuted sex. Not planned.',pd.DataFrame({'Pathway':q.via,'MESA SMD':q.MESA,'MESA FDR':q.MESA_FDR,'ImmVar SMD':q.ImmVar,'CI95 low':q.inf,'CI95 high':q['sup'],'ImmVar FDR':q.FDR,'Mean with permuted sex':q.artefatto_medio_ImmVar,'P against control':q.p_controllo_ImmVar,'FDR against control':q.FDR_controllo}))
q=pd.read_csv(F6+'01_frazioni_FvsM.csv'); ad('Cell fractions','Estimated cell fractions, women vs men. Rows without FDR are sums of populations.',q[['pop','coorte','SMD','inf','sup','p','FDR']].rename(columns={**E1,'pop':'Population','coorte':'Cohort'}))
q=pd.read_csv(F6+'01_arricchimento.csv'); ad('Cell type enrichment','Signature genes among genes specific to each cell population, Fisher test.',pd.DataFrame({'Population':q['pop'],'Direction':q.verso.map({'piu_alti_F':'higher in women','piu_alti_M':'higher in men'}),'Gene set':q.insieme.replace({'MESA':'MESA signature','replicati':'replicated in ImmVar'}),'Specific genes':q.n_pop,'Overlap':q.n,'Odds ratio':q.OR.replace(float('inf'),float('nan')),'P':q.p,'FDR':q.FDR}))
q=pd.read_csv('../05_composition_methylation/tabelle/02_metilazione_geni.csv').sort_values('p_gene'); ad('Methylation','One CpG site per gene in MESA, the one best linked to expression within each sex. Differences are SMDs, women vs men.',pd.DataFrame({'Gene':q.gene,'CpG':q.CpG,'Chromosome':q.CHR,'Region':q.regione,'Sites tested':q.n_CpG,'r women':q.r_F,'r men':q.r_M,'P gene':q.p_gene,'FDR link':q.FDR_assoc,'Methylation SMD':q.dM,'CI95 low':q.dM_inf,'CI95 high':q.dM_sup,'FDR methylation':q.dM_FDR,'Expression SMD':q.dE,'Coherent':q.successo.map({True:'yes',False:'no'}),'Gene set':q.gruppo.map({'replicati':'replicated','firma, non replicati':'signature, not replicated','fuori firma':'outside the signature'}),'Share accounted for':q.quota_spiegata}))
q=pd.read_csv(F7+'01_geni_interazione.csv').sort_values('p'); ad('Sex by calcium genes','Interaction of sex with log(CAC + 1), slope in women minus slope in men, per standard deviation.',q[['gene','SMD','inf','sup','p','FDR']].rename(columns=E1))
q=pd.read_csv(F7+'01_hallmark_interazione.csv').sort_values('p'); ad('Sex by calcium pathways','The same for the 50 Hallmark pathways.',q[['gene','SMD','inf','sup','p','FDR']].rename(columns={**E1,'gene':'Pathway'}))
q=pd.read_csv(F7+'01_CAC_entro_sesso.csv').sort_values('tutti_p'); ad('Calcium by sex','Association of log(CAC + 1) with each gene, per standard deviation: all participants, women, men.',q.rename(columns={'gene':'Gene','tutti':'All SMD','tutti_p':'All P','tutti_FDR':'All FDR','F':'Women SMD','F_p':'Women P','F_FDR':'Women FDR','M':'Men SMD','M_p':'Men P','M_FDR':'Men FDR'}))
VN={'raccolta':'Collection','via':'Gene set','geni comuni':'Genes','MESA':'MESA SMD','MESA_inf':'MESA CI95 low','MESA_sup':'MESA CI95 high','MESA_p':'MESA P','MESA_FDR':'MESA FDR','ImmVar':'ImmVar SMD','ImmVar_inf':'ImmVar CI95 low','ImmVar_sup':'ImmVar CI95 high','ImmVar_p':'ImmVar P','ImmVar_FDR':'ImmVar FDR','FDR<0,05 in entrambe':'FDR < 0.05 and same direction in both','MESA_FDR_controllo':'MESA FDR, permuted-sex control','ImmVar_FDR_controllo':'ImmVar FDR, permuted-sex control','regge al sesso permutato':'Beyond permuted sex in both','MESA_senza200':'MESA SMD without the 200 genes','MESA_senza200_p':'MESA P without the 200 genes','ImmVar_senza200':'ImmVar SMD without the 200 genes','ImmVar_senza200_p':'ImmVar P without the 200 genes'}
yn=lambda d:d.assign(**{c:d[c].map({True:'yes',False:'no'}) for c in d.columns if d[c].dtype==bool})
r=pd.read_csv('tabelle/vie_robuste.csv'); assert len(r)==83; w0=pd.read_csv('tabelle/vie_senza.csv').set_index('via'); r['MESA_senza200']=w0.MESA_senza200.reindex(r.via).values; r['MESA_senza200_p']=w0.MESA_senza200_p.reindex(r.via).values
r=r.sort_values(['gruppo','ImmVar'],ascending=[True,False]); r=r[['gruppo']+[c for c in r.columns if c!='gruppo']]
r=r[['via']+[c for c in r.columns if c!='via']]; ad('Robust gene sets','The 83 gene sets higher in women in MESA and ImmVar that met every criterion. Group, sets with many genes in common. Adjusted, adjusted for cell fractions. Exploratory.',r.rename(columns={**VN,'gruppo':'Group','MESA_c':'MESA SMD adjusted','ImmVar_c':'ImmVar SMD adjusted','ImmVar_c_FDR_controllo':'ImmVar adjusted FDR, permuted-sex control'}))
for k,n,de in (('senza','Gene sets not adjusted','not adjusted for cell fractions'),('con','Gene sets adjusted','adjusted for cell fractions')):
    q=pd.read_csv(f'tabelle/vie_{k}.csv').sort_values('ImmVar_p'); ad(n,f'6,387 gene sets, women vs men in MESA and ImmVar, {de}. FDR within collection. Exploratory.',yn(q)[['via']+[c for c in VN if c!='via']].rename(columns=VN))
o=None
for k,n in (('verifica_vie_malati','Pooled patients'),('verifica_vie_controlli','Pooled controls')):
    q=pd.read_csv(f'tabelle/{k}.csv'); q=q[q.via!='COMPLESSIVO'].set_index('via')[['random_SMD','random_inf','random_sup','random_p','random_FDR','common_SMD','common_p','common_FDR','bayes_SMD','bayes_inf','bayes_sup']].rename(columns=ren).add_prefix(n+' | '); o=q if o is None else o.join(q)
q=pd.read_csv('tabelle/verifica_vie_GSE90074.csv'); q=q[q.via!='COMPLESSIVO']
for k,n in (('malati','GSE90074 patients'),('controlli','GSE90074 controls'),('tutti','GSE90074 all')): o=o.join(q[q.gruppo==k].set_index('via')[['SMD','inf','sup','p_perm','FDR']].rename(columns={'inf':'CI95 low','sup':'CI95 high','p_perm':'P'}).add_prefix(n+' | '))
assert len(o)==83 and set(o.index)==set(r.via); ad('Robust sets other cohorts','The 83 robust gene sets, women vs men, in the four small data sets with both sexes (pooled) and in GSE90074. FDR over 83 sets.',o.reset_index().rename(columns={'via':'Gene set'}))
q=pd.read_csv('tabelle/auc_04_geni_modello.csv'); ad('Sex classifier genes','Genes with a non-zero weight in the classifier trained on all MESA participants. Positive weight, points to women. Frequency, share of 12 repeats of the penalty choice with a non-zero weight.',q.rename(columns={'gene':'Gene','peso':'Mean weight','frequenza':'Frequency'}))
for FN,TI,SS in ((2,'sex signature in monocytes',N),(3,'meta-analysis of five data sets, external validation and matched MESA pairs',S)):
  W=Workbook(write_only=True)
  ws=W.create_sheet('README'); ws.column_dimensions['A'].width=26; ws.column_dimensions['B'].width=100; ws.column_dimensions['C'].width=10
  ws.append([cell(ws,f'Additional file {FN}: {TI}',True)]); ws.append([])
  for a in ('SMD: standardised mean difference (Hedges g). Patients vs controls, positive if higher in patients or with plaque. F vs M, positive if higher in women.','P: raw P value. FDR: Benjamini-Hochberg false discovery rate within the analysis. HK: Hartung-Knapp. CI95: 95% confidence interval. Prediction: 95% prediction interval.','Genes on the X and Y chromosomes are excluded from the comparisons of women with men and from the meta-analysis. The external data sets of the patients vs controls comparison list all measured genes.','No individual-level data are included. Methods are in Additional file 1.'): ws.append([cell(ws,''),cell(ws,a,wr=True)])
  ws.append([]); ws.append([cell(ws,'Sheet',True),cell(ws,'Content',True),cell(ws,'Rows',True)])
  for n,de,d in SS: ws.append([cell(ws,n),cell(ws,de,wr=True),cell(ws,len(d))])
  for n,de,d in SS:
    assert len(n)<=31; d=d.copy()
    for c in d.select_dtypes('float'): d[c]=[None if x!=x else float(f'{x:.4g}') for x in d[c]]
    ws=W.create_sheet(n); ws.freeze_panes='B2'; ws.auto_filter.ref=f'A1:{L(d.shape[1])}{len(d)+1}'; ws.row_dimensions[1].height=45
    for j,c in enumerate(d.columns): ws.column_dimensions[L(j+1)].width=48 if c in('Pathway','Gene set','Analysis','Population') else 16 if j==0 else 13
    ws.append([cell(ws,c,True) for c in d.columns])
    for r in d.astype(object).where(d.notna(),None).itertuples(index=False): ws.append(list(r))
    print(n,d.shape,list(d.columns)[:9])
  W.save(f'Additional file {FN}.xlsx')
