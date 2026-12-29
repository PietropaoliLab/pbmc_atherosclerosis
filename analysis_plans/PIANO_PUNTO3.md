# Punto 3: sesso per calcio coronarico (CAC) in MESA

Scritto prima di calcolare qualunque interazione sesso x CAC. Registro interno, non una preregistrazione pubblica.

## Che cosa si sapeva gia
- Nessuna interazione placca carotidea x sesso su 1.071 persone.
- Associazione del CAC con i 12 geni, il ferro, ARID5B e PDLIM7, senza distinzione per sesso (Fase 2).
- Firma M/F e sua replica in ImmVar (punti 1 e 2).

## Domanda
La differenza di espressione tra donne e uomini nei monociti cambia con la quantita di calcio coronarico?

## Dati e modello
MESA, monociti CD14+, persone con CAC noto e sesso genetico concorde con il codice. Esposizione: log(CAC + 1), standardizzata su tutti. Coefficiente di interesse: pendenza nelle donne meno pendenza negli uomini, in SMD per una DS di log(CAC + 1). Aggiustamento: eta, codice razza-sesso-centro, CAC, eta x sesso, chip come effetto casuale. Eta x sesso serve perche eta e CAC sono legati.

## Test principale (uno solo)
Punteggio dei 200 geni della firma replicati in ImmVar (media degli z con il segno di MESA): interazione sesso x CAC, due code, soglia p < 0,05.

## Test secondari
1. Tutti i geni autosomici: interazione, FDR < 0,05; numero di geni con p < 0,05 contro 1.000 permutazioni dei residui.
2. 50 vie Hallmark: interazione, FDR sulle 50.
3. Pendenze del CAC separate in donne e uomini: geni con FDR < 0,05 e correlazione tra le due liste. Descrittivo.

## Sensibilita del test principale
Firma intera (1.975 geni); senza eta x sesso; CAC > 0 contro 0; CAC >= 100 contro < 100; corretto per composizione cellulare; aggiustato anche per placca.

## Come si legge
- p < 0,05 nel test principale e stesso segno nelle sensibilita: il CAC modifica la firma. Resterebbe da replicare.
- p >= 0,05: nessuna prova. Si riporta l'intervallo di confidenza e la minima interazione rilevabile con potenza 80%, per dire che cosa si puo escludere.
- Un risultato nullo si riporta e non si cercano altre misure di malattia.

Seme 2026.
