# 04 - Copia in CSV i risultati delle vie (08_pathways_classifier/pathways) e del classificatore (08_pathways_classifier/classifier) usati da testo e tabelle. Nessun ricalcolo.
# Uso: python 04_tabelle_vie_auc.py <08_pathways_classifier> <cartella tabelle>
import sys,shutil,pandas as pd
A,O=sys.argv[1:3]; D6=A+'/pathways/'; D7=A+'/classifier/'
f=D6+'Vie F-M in MESA e ImmVar.xlsx'; g=D6+'Verifica 83 vie - meta-analisi e GSE90074.xlsx'
for s,n in (('Senza correzione','vie_senza'),('Con correzione','vie_con'),('Robuste','vie_robuste')): pd.read_excel(f,sheet_name=s).to_csv(f'{O}/{n}.csv',index=False)
for s,n in (('Punteggio complessivo meta','verifica_meta'),('Punteggio complessivo GSE90074','verifica_GSE90074'),('Meta malati','verifica_vie_malati'),('Meta controlli','verifica_vie_controlli'),('GSE90074','verifica_vie_GSE90074')): pd.read_excel(g,sheet_name=s).to_csv(f'{O}/{n}.csv',index=False)
for n in ('02_auc','02_modello_unico','02_calibrazione','03_estrazioni','04_esterna','04_geni_modello','04_sesso_permutato','06_senza_sospetti'): shutil.copyfile(f'{D7}{n}.csv',f'{O}/auc_{n}.csv')
