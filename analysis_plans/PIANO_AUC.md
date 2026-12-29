# AUC di un modello che distingue monociti di donne e di uomini, con e senza placca
Scritto il 28 dicembre 2026, prima di calcolare qualunque AUC. Registro interno, non preregistrazione. Analisi esplorativa, fuori dal manoscritto.

Gia noto: in MESA 1.975 geni autosomici diversi F-M, 200 replicati in ImmVar, punteggio della firma replicato. Un'AUC sopra 0,5 e quindi attesa; la domanda e quanto sia alta e se cambi con la placca.

- Dati: MESA, monociti CD14+, 1.071 persone (placca 345 F e 398 M; senza placca 178 F e 150 M). ImmVar, monociti di sani, 251 F e 198 M. Placca = malattia subclinica.
- Predittori: solo geni autosomici, nessuna variabile clinica. Esito: sesso.
- Modello principale: regressione logistica elastic net (alpha 0,5; lambda scelto nella cross-validation interna). Confronti: ridge, random forest, xgboost. Riferimenti: sola eta; un solo gene scelto nell'addestramento.
- Verifica interna: 10 parti, ripetuta 10 volte; un chip intero sta tutto in addestramento o tutto in verifica. Standardizzazione e scelta dei geni solo nell'addestramento. AUC media sulle ripetizioni, IC 95% di DeLong (non include la variabilita dell'addestramento).
- Verifica esterna: modello costruito solo su MESA (con placca; senza placca; tutti), sui geni comuni, applicato a ImmVar. Z-score per gene entro coorte, senza usare il sesso.
- Malati contro sani, due confronti: (1) modelli separati con la stessa numerosita (malati ridotti a 178 F e 150 M, 20 estrazioni), p da 500 permutazioni della placca entro sesso; (2) un modello unico, AUC nei due gruppi sulle previsioni fuori campione, DeLong. Differenza affermata solo se p < 0,05 in entrambi.
- Controlli: sesso permutato entro chip (100 volte); esclusi i geni con paraloghi su X o Y; esclusi i 20 geni piu forti dell'addestramento; eta rimossa.
- Calibrazione: pendenza, intercetta e Brier sulle previsioni fuori campione.
Seme 2026. Ogni risultato si riporta.

Aggiunta, sempre prima di qualunque AUC: paraloghi da Ensembl BioMart (28 dicembre 2026), soglia identita proteica >= 50% con un gene su X o Y. Ridge, random forest e xgboost con 3 ripetizioni invece di 10, per tempo di calcolo. Modelli dei malati ridotti a 178 F e 150 M applicati anche a ImmVar.
