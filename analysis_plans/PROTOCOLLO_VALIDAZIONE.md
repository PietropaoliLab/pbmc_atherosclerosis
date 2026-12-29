# Validazione esterna: ipotesi e metodo fissati prima di aprire l'espressione

Scritto prima di leggere i valori di espressione di MESA (GSE56045), GSE113079 e GSE90074. Erano stati letti solo i metadati clinici. Non e una preregistrazione pubblica: i dataset erano noti e i lavori originali pubblicati.

## Dataset e confronto
| Dataset | Cellule | Confronto principale | Aggiustamento |
|---|---|---|---|
| MESA, GSE56045 | monociti CD14+ | placca carotidea presente (punteggio >= 1) contro assente | eta, razza-sesso-centro, chip come effetto casuale |
| GSE113079 | PBMC, solo uomini | coronaropatici contro sani | nessuna covariata disponibile |
| GSE90074 | PBMC | coronaropatia ostruttiva contro non ostruttiva | sesso, ascendenza, diabete, lotto (batchid) |

I 5 studi della meta-analisi non cambiano. I tre dataset non entrano nella meta-analisi.

## Ipotesi
1. **Geni:** i 12 geni con FDR random < 0,05 nell'analisi principale (tutti) differiscono nella stessa direzione.
2. **Ferro:** il punteggio GOBP_INTRACELLULAR_IRON_ION_HOMEOSTASIS (media degli Z) e piu alto nei malati.
3. **Geni immediati:** il punteggio dei 30 geni non ha una direzione costante tra dataset.
4. **Sesso (solo MESA):** interazione placca x sesso per i 12 geni e il ferro; geni autosomici diversi tra F e M con e senza placca, e loro accordo con le SMD F-M della meta-analisi.

## Regole
- Misura: SMD (g di Hedges dal modello lineare) con IC 95% e p a due code. FDR di Benjamini-Hochberg sui 12 geni entro dataset; ferro e geni immediati: p singola.
- Replicazione di un gene in un dataset: stessa direzione e FDR < 0,05.
- Analisi secondarie in MESA: punteggio di placca e log(CAC + 1) come variabili continue; aggiustamento per i punteggi di contaminazione cellulare (linfociti B e T, NK, neutrofili). In GSE90074: classe di gravita 0-4 come tendenza.
- Accordo globale: correlazione tra SMD della meta-analisi e del dataset, confrontata con 1.000 permutazioni della malattia.
- Un gene con piu sonde: la sonda con media piu alta, come nell'analisi principale. Sesso controllato con XIST e geni Y.
- Seme 2026. Ogni risultato si riporta, anche se nullo o opposto.
