# Deconvoluzione dei 5 dataset e di MESA: piano fissato prima dei confronti

Analisi esplorativa chiesta da Davide Pietropaoli il 27 dicembre 2026, dopo aver visto i risultati della meta-analisi e della validazione. Non e preregistrata pubblicamente. Dataset: i 5 della meta-analisi e MESA (GSE56045). GSE90074 e GSE113079 non entrano.

## Stima delle frazioni
- Metodo principale: regressione nu-SVR (algoritmo di CIBERSORT, codice proprio con e1071) su una firma costruita da GSE107011 (29 popolazioni del sangue separate, 4 donatori).
- Popolazioni: linfociti B, plasmablasti, T CD4, T CD8, T gamma-delta e MAIT, NK, monociti classici, intermedi e non classici, dendritiche mieloidi e plasmacitoidi, neutrofili, basofili.
- Metodi di confronto: EPIC (BRef), quanTIseq (TIL10), MCPcounter.
- Una popolazione e affidabile in un tipo di preparazione se r >= 0,80 tra frazione vera e stimata in miscele simulate con un donatore non usato per la firma.
- Controlli attesi: pochi monociti non classici in GSE23746 (CD16 eliminati); accordo con i punteggi di contaminazione depositati in MESA.

## Confronti (malati meno controlli; in MESA placca >= 1 meno assente)
1. Frazioni (arcoseno della radice): SMD con gli stessi modelli della meta-analisi. Meta-analisi separate per PBMC (2) e monociti (3), e per tutti e 5. FDR entro ogni confronto. MESA come replicazione: stesso segno e FDR < 0,05.
2. Geni corretti per frazioni. PBMC: T, B, NK, monociti. Monociti: intermedi, non classici, linfociti. Esiti: geni con FDR < 0,05, correlazione media tra studi, Q/gl medio. Controllo: 200 insiemi di covariate simulate con la stessa associazione alla malattia.
3. Segnale per linea cellulare: punteggio dei geni specifici di ogni popolazione (fino a 100), con e senza correzione per le frazioni. Nei PBMC, modello con interazione malattia x frazione di monociti per separare l'effetto nei monociti e nei linfociti.
4. Analogie: correlazione tra dataset dei profili per popolazione; confronto dell'effetto attribuito ai monociti nei PBMC con quello nei monociti purificati e in MESA. P da 1.000 permutazioni della malattia entro strato.

## Regole
Seme 2026. Geni X e Y esclusi. p cruda e FDR sempre. Tutti i risultati si riportano, anche nulli. Le coppie appaiate MESA (244) sono un'analisi di sensibilita.
