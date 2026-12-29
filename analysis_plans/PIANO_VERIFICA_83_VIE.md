# Piano: verifica delle 83 vie F contro M nella meta-analisi e in GSE90074
Scritto il 28 dicembre 2026, prima di calcolare o aprire i risultati delle 83 vie in queste coorti.

## Che cosa si sapeva gia
- Nell'analisi del 26 dicembre nessuna di 5.214 vie aveva FDR < 0,05 tra F e M in questi studi. Parte delle 83 vie era tra quelle; i loro valori singoli non sono stati riaperti per scrivere questo piano.
- Il punteggio della firma genica era 0,55 in GSE90074 e circa 0 in GSE250283 e GSE27034. Le 83 vie sono state scelte in MESA e ImmVar, non qui.

## Dati
- Meta-analisi: i cinque studi, tutti i campioni. GSE23746 ha solo uomini: F contro M non stimabile. Restano GSE27034 e GSE250283 (PBMC), GSE229044 e GSE282042 (monociti, 1-2 donne per gruppo).
- GSE90074 (PBMC, 143 persone): verifica esterna, mai unita alla meta-analisi.
- Malati e controlli sempre separati. In GSE250283 i 15 sani senza diabete sono controlli. Sesso genetico.

## Metodo
- Punteggio della via: media degli z-score dei geni autosomici misurati (almeno 5 geni), z per gene, studio e gruppo. SMD > 0: piu alta in F, la direzione attesa per tutte le 83.
- Meta-analisi: stesso modello e stesse correzioni tecniche dell'analisi del 26 dicembre (script 19). Random effects (REML, principale), common effect, bayesiana (mu ~ N(0,1), tau ~ semi-Normale(0,5)). P da 10.000 permutazioni del sesso entro studio e strato, a due code. FDR sulle 83 vie, per gruppo e modello.
- GSE90074: modello lineare con etnia, diabete e lotto; malati = coronaropatia ostruttiva, controlli = senza. In piu tutti insieme, con la malattia nel modello, come nel manoscritto. 10.000 permutazioni entro lotto.

## Esiti e regole
1. **Principale:** punteggio complessivo (media delle 83 vie), F contro M, in malati e controlli. Confermato se SMD > 0 con p < 0,05 (random effects nella meta-analisi).
2. **Singole vie:** confermata se SMD > 0 e FDR < 0,05 (random effects).
3. Descrittivi: numero di vie con SMD > 0, confrontato con le permutazioni; differenza malati meno controlli sul punteggio complessivo; SMD minima rilevabile con potenza 80%.
4. Sensibilita sul punteggio complessivo: soli due studi PBMC; esclusi i geni specifici di una popolazione cellulare.
5. Un risultato non significativo non smentisce MESA e ImmVar: potenza bassa e cellule diverse. Un risultato positivo in PBMC puo dipendere dai linfociti.
Seme 2026.
