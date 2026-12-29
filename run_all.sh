#!/usr/bin/env bash
# Runs the whole analysis in order. Usage: bash run_all.sh [first_step] [last_step]   (steps 1 to 9)
# Stops at the first error. One log per script is written next to each step folder.
set -euo pipefail
export PROJECT_ROOT="$(cd "$(dirname "$0")" && pwd)"
export TMPDIR="${TMPDIR:-/tmp}" OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
A=${1:-1}; Z=${2:-9}; METH="${METH_FILE:-$PROJECT_ROOT/data/meth/GSE56046_methylome_normalized.txt.gz}"
on() { [ "$1" -ge "$A" ] && [ "$1" -le "$Z" ]; }
r() { local d="$PROJECT_ROOT/$1" s="$2" p="${3:-}"; shift 2; [ $# -gt 0 ] && shift; mkdir -p "$d/../figure" "$d/../tabelle"
  local n="${s%%_*}"; echo "$(date +%T)  $d/$s" | sed "s|$PROJECT_ROOT/||"; (if [ -n "${UP:-}" ]; then cd "$d/.."; Rscript "script/$s" "$@"; else cd "$d"; Rscript "$s" "$@"; fi > "$d/../$p$n.log" 2>&1) || { echo "FAILED, see $d/../$p$n.log"; exit 1; }; }

if on 1; then
  for s in 01_matrici 02_controlli 03_metadati 04_decisioni; do r 01_upstream/matrici_5_studi $s.R matrici_; done
  r 01_upstream/vie 01_msigdb.R vie_
  for s in 05_zscore_smd 06_test_FvsM 11_metaanalisi 12_permutazioni 19_vie 20_vie_figure; do r 01_upstream/zscore_smd $s.R FvsM_; done
  for s in 01_geni 02_repliche_bayes 03_vie 04_vie_fini 08_confronto; do r 01_upstream/malattia $s.R malattia_; done
fi
if on 2; then
  for s in 00b_hartung_knapp_metafor 01_pulizia 02_robustezza_geni 03_vie_scenari 04_prelievo_composizione 04b_controllo_negativo 05a_dati_esterni 05b_validazione 05c_controllo_limma 07_figure_principali 10b_excel_MESA 11b_matching_MESA 13_MESA_appaiati 14_MESA_appaiati_figura_excel; do r 02_validation/script $s.R; done
fi
if on 3; then for s in 01_firma_frazioni 01b_piattaforma; do UP=1 r 03_cell_fractions/script $s.R; done; fi
if on 4; then for s in 01_replica 02_figura_excel; do r 04_sex_replication/script $s.R; done; fi
if on 5; then
  for s in 01_composizione 01b_vie_controllo; do r 05_composition_methylation/script $s.R; done
  r 05_composition_methylation/script 02_metilazione.R "" "$METH" ""
  r 05_composition_methylation/script 03_figura_excel.R
  r 05_composition_methylation/script 04_differenze_grezze.R
fi
if on 6; then for s in 01_sesso_CAC 02_controlli_figura 03_punteggio_placca; do r 06_coronary_calcium/script $s.R; done; fi
if on 7; then
  r 07_figures_tables/script 01_numeri.R
  r 07_figures_tables/script 02_figure.R "" "$PROJECT_ROOT/07_figures_tables/figure"
fi
if on 8; then
  for s in 03_vie_MESA_ImmVar 04_excel_vie_coorti 05_verifica_83_vie 06_excel_verifica; do r 08_pathways_classifier/pathways $s.R pathways_; done
  for s in 01_dati 02_interna; do r 08_pathways_classifier/classifier $s.R classifier_; done
  r 08_pathways_classifier/classifier 03_malati_sani.R classifier_ 500
  for s in 04_esterna 05_paraloghi_esterna 06_senza_sospetti 07_confronto_senza_sospetti 08_curve_roc; do r 08_pathways_classifier/classifier $s.R classifier_; done
  python3 "$PROJECT_ROOT/07_figures_tables/script/04_tabelle_vie_auc.py" "$PROJECT_ROOT/08_pathways_classifier" "$PROJECT_ROOT/07_figures_tables/tabelle"
  r 07_figures_tables/script 03_figura_vie.R "" "$PROJECT_ROOT/07_figures_tables/figure"
  (cd "$PROJECT_ROOT/07_figures_tables" && python3 dati_suppl.py > dati_suppl.log 2>&1)
fi
if on 9; then # needs steps 2 to 4 and 8
  for s in 01_dati_coorti 02_meta_coorti 03_simulazione 04_curve_monociti 05_figura_S10 06_supplementari; do r 09_classifier_cohorts/script $s.R; done
fi
echo "$(date +%T)  done"
