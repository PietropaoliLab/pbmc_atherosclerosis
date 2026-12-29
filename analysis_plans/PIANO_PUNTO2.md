# Punto 2: composizione cellulare e metilazione della firma M/F

Scritto prima di confrontare le frazioni cellulari tra F e M e prima di leggere i dati di metilazione. Registro interno. Esplorativo: la domanda nasce dai risultati del punto 1, dove tra i geni replicati c'erano CD1C, CD1A e FCGR2B, espressi anche dalle cellule dendritiche.

## 2A. Composizione cellulare
**Domanda:** la firma M/F resta dopo aver tenuto conto delle altre cellule presenti nel campione?

- Frazioni: stesso metodo della deconvoluzione gia fatta (nu-SVR, riferimento GSE107011, correzione di piattaforma), in MESA e ImmVar con gli stessi geni di firma cellulare.
- Confronto F-M delle 13 popolazioni in ogni coorte, FDR sulle 13. In MESA anche i 4 punteggi di contaminazione depositati.
- Correzione principale: linfociti totali, mDC, pDC, neutrofili, basofili, monociti CD16+ (radice-arcoseno). Sono affidabili nelle miscele simulate (r >= 0,80), tranne i CD16+.
- Per evitare circolarita, i geni usati per stimare le frazioni e i geni specifici di popolazione (fino a 100 ciascuna) sono tolti dalla firma M/F.
- La firma e ricalcolata in MESA con la correzione e provata in ImmVar con la stessa correzione.

**Regola di decisione (ImmVar):** x = punteggio corretto / punteggio non corretto, a parita di geni ammessi.
- Non spiegata dalla composizione misurabile: punteggio corretto > 0 con p < 0,05 e x >= 0,5.
- In gran parte composizione: x < 0,5 oppure p >= 0,05.

Sensibilita: punteggi di marcatori al posto delle frazioni; punteggi depositati in MESA; sola correzione per mDC. Arricchimento dei geni della firma nei geni specifici di ogni popolazione (Fisher, FDR).

## 2B. Metilazione (GSE56046, stesse persone di MESA)
**Domanda:** le differenze M/F di espressione sono accompagnate da differenze di metilazione coerenti?

- Geni: quelli della firma replicati in ImmVar al punto 1. Controllo: geni autosomici misurati, fuori dalla firma, appaiati per numero di CpG ed espressione media.
- CpG autosomici annotati al gene (Illumina 450K). Esclusi i CpG con sonde note per ibridare con altre sedi o con varianti comuni, se la lista e disponibile.
- Per ogni gene il CpG piu correlato all'espressione DENTRO ciascun sesso (correlazioni combinate), cosi la scelta non dipende dalla differenza F-M. FDR sui geni, con correzione per il numero di CpG.
- Coerenza: segno della differenza F-M attesa dal CpG uguale a quello osservato nell'espressione.
- Misure: quota di geni con CpG associato, differenza F-M nel CpG (FDR < 0,05) e coerenza, contro i controlli; differenza F-M residua dopo aver aggiunto il CpG al modello.
- Modelli: eta, placca, chip come effetto casuale, composizione.

**Sostenuta** se la quota di geni con CpG associato, diverso tra i sessi e coerente e maggiore che nei controlli (p < 0,05, 1.000 estrazioni). Sarebbe un'associazione, non una prova di causa.

Seme 2026. Ogni risultato si riporta, anche se nullo o opposto.
