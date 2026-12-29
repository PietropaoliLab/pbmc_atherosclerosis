# Curve ROC a tre linee con monociti stimati dai PBMC
Scritto il 29 dicembre 2026, prima di calcolare qualunque AUC sui monociti stimati. Richiesta di Davide Pietropaoli. Esplorativa.
Gia noto: AUC pesate sui dati non deconvoluti (Tabella S17): PBMC 0,64 malati e 0,65 controlli; monociti 0,96 e 0,96.

- Figura: 3 pannelli (tutti; controlli; malati) e 3 linee: (1) tutta la meta-analisi, PBMC e monociti come misurati; (2) monociti stimati dai PBMC (GSE27034, GSE250283); (3) monociti misurati (GSE229044, GSE282042) piu monociti stimati dai PBMC.
- Modello di MESA, 223 geni, pesi fissi, nessun riaddestramento.
- Espressione dei monociti per campione: non esiste nel progetto, solo le frazioni (nu-SVR, 27 dicembre). Stima bayesiana per gene e campione (logica di TCA e bMIND, codice proprio, pacchetti non installati). Scala lineare: x = somma f_k z_k + errore. Media per popolazione: profilo di GSE107011 portato alla scala dello studio, aggiornato con i dati. Variabilita tra persone: CV 0,25 per ogni popolazione; errore 0,10 del totale. La stima e la media a posteriori di z nei monociti. Non usa il sesso ne la malattia.
- Punteggio: due versioni, (a) z-score per gene; (b) z-score per l'affidabilita del gene (radice della quota di varianza dovuta ai monociti). Si sceglie quella con AUC maggiore nelle miscele simulate, prima di vedere i dati reali; l'altra e sensibilita.
- Prova di affidabilita: monociti veri di ImmVar mescolati con profili di altre cellule di GSE107011 variabili tra persone, senza effetto del sesso; variabilita indipendente o in comune con i monociti (rho 0,5); frazioni con errore. Si confrontano profilo vero e stimato (r per gene) e AUC di monociti puri, miscela, monociti stimati. Controllo di specificita sui dati reali: stesso punteggio sui linfociti T stimati.
- Unione degli studi: ROC di ogni studio e gruppo, media con pesi n1n0/(n1+n0+1); l'area e l'AUC pesata della Tabella S17. Donne e uomini confrontati solo entro studio e gruppo; GSE23746, solo uomini, non contribuisce. Ogni persona conta una volta per linea. p da 10.000 permutazioni del sesso entro studio e gruppo. Sensibilita: campioni uniti in una sola ROC, con GSE23746.
- Qualunque sia l'AUC, se nelle miscele la stima non supera la miscela non deconvoluta la deconvoluzione si dichiara non informativa.
Seme 2026.

Scelta fatta dopo le miscele simulate e prima dei dati reali: versione (a), z-score per gene (AUC mediana 0,660 e 0,828; media 0,744) contro (b) (0,681 e 0,805; media 0,743). E anche la regola del progetto.
