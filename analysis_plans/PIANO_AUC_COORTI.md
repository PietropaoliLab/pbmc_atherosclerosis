# Modello F/M di MESA applicato alla coorte della meta-analisi
Scritto il 29 dicembre 2026, prima di calcolare qualunque AUC in questi studi. Registro interno, non preregistrazione. Esplorativa. Richiesta di Davide Pietropaoli.

Gia noto: AUC 0,93 in ImmVar; punteggio della firma (1.975 geni) in questi studi: GSE250283 -0,02; GSE27034 0,06; GSE282042 1,13; GSE229044 1,62; GSE90074 0,55 (SMD). Le 83 vie non sono confermate.

- Modello: elastic net gia costruito su tutta MESA, 223 geni, pesi fissi (04_geni_modello.csv). Nessun riaddestramento. I geni non misurati sono tolti; si riporta quanti sono e la quota di peso.
- Studi: GSE27034 e GSE250283 (PBMC), GSE229044 e GSE282042 (monociti). GSE23746 ha solo uomini: AUC non calcolabile. GSE90074 (PBMC) a parte.
- Malati e controlli separati. Z-score per gene entro studio e gruppo, senza usare il sesso. GSE250283: i 15 sani stanno nei controlli. GSE282042: tutti i campioni.
- Misura: AUC per studio, IC 95% di Newcombe (metodo 5), p esatta di Wilcoxon. Mai campioni di studi diversi nello stesso confronto.
- Combinazione, separata per malati e controlli: AUC pesata entro studio con p da 10.000 permutazioni del sesso entro studio (test principale, bilaterale); random effects REML, common effect e bayesiana (mu ~ N(0,1), tau ~ semi-N(0,5)) sul logit dell'AUC.
- Tessuto: le stesse stime per PBMC e monociti; confronto tra i due con tutti gli strati (studio x gruppo). Risultato secondario.
- Riferimento: quale AUC ci si aspetta se il segnale fosse forte come in ImmVar? Da ImmVar 1.000 estrazioni con la stessa numerosita F/M e gli stessi geni disponibili in ogni studio, z-score ricalcolati.
- Sensibilita: modello di MESA senza geni con copie su X/Y; donatori di GSE282042 accorpati; lotto tolto dall'espressione (GSE27034, GSE250283); modello ricostruito solo su MESA con i geni misurati in ogni studio.
- Interpretazione: segnale visibile se p < 0,05 nel test principale. AUC vicina a 0,5 nei PBMC non dimostra che la firma sia solo dei monociti.
Seme 2026. Ogni risultato si riporta.
