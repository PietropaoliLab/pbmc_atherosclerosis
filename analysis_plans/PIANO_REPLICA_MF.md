# Replica della firma M/F di MESA in coorti indipendenti

Scritto prima di leggere i valori di espressione di ImmVar (GSE56034) e prima di confrontare F e M in GSE90074. Registro interno, non una preregistrazione pubblica.

## Che cosa si sapeva gia
- MESA: 1.442 geni autosomici diversi tra F e M con placca, 264 senza; rho 0,30 tra i due gruppi.
- Nei nostri quattro studi con entrambi i sessi la correlazione con MESA, separando malati e controlli, era circa 0,03 (p 0,34 e 0,40).
- Lu et al. 2023 non riportano in ImmVar le differenze di sesso viste nei coronaropatici.

## Domanda
La firma M/F dei monociti di MESA si ritrova in persone, laboratori e piattaforme diverse?

## Scoperta
MESA, monociti CD14+, persone con placca nota e sesso genetico concorde con il codice. F contro M, solo autosomi, aggiustato per eta e placca, chip come effetto casuale. Firma: geni con FDR < 0,05, con il loro segno.

## Repliche
- **Principale:** ImmVar GSE56034, monociti CD14+CD16- di sani, Affymetrix. Un campione per donatore (quello senza suffisso di replica, altrimenti il primo). Sesso dichiarato, verificato con geni Y e XIST; discordi esclusi. Aggiustamento: eta e lotto.
- **Secondarie (PBMC, cellule miste):** GSE90074, GSE250283, GSE27034, aggiustate per malattia e lotti. Combinate con modello casuale, comune e bayesiano.
- **Solo descrittive:** GSE282042 (3 campioni F) e GSE229044 (4 F), monociti. GSE23746 e GSE113079 sono di soli uomini.

## Misure
1. Punteggio della firma per persona: media degli z dei geni della firma, con il segno di MESA. SMD F meno M; p da 10.000 permutazioni del sesso entro lotto.
2. Correlazione di Spearman tra le SMD di MESA e della coorte su tutti gli autosomi comuni; 1.000 permutazioni.
3. Singoli geni della firma: stessa direzione e FDR < 0,05 entro la firma; confronto con le permutazioni.
4. 50 vie Hallmark: FDR < 0,05 in MESA, poi stessa direzione e FDR < 0,05 (tra quelle portate avanti) in ImmVar. TNF via NF-kB e risposta infiammatoria sono quelle citate nel manoscritto e si riportano comunque.

## Regola di decisione, solo su ImmVar
- **Replicata:** punteggio > 0 e rho > 0, entrambi con p < 0,05.
- **Parziale:** uno solo dei due.
- **Non replicata:** nessuno dei due.
Le vie si giudicano a parte: una firma di geni replicata non basta per dire che l'infiammazione e piu alta nelle donne.

## Sensibilita
- Massimo raggiungibile: MESA divisa a meta 100 volte, firma in una meta e punteggio nell'altra.
- Senza i 20 geni piu forti (possibili sonde che ibridano con i cromosomi sessuali).
- ImmVar aggiustata per ascendenza, dove nota.

Seme 2026. Ogni risultato si riporta, anche se nullo o opposto.
