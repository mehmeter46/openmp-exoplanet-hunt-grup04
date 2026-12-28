#!/usr/bin/env bash
# olcum.sh — Rapor tablolarındaki tüm süre ölçümlerini alır (Grup 04).
# Ölçüm düzeneği bench.h'dir: 1 ısınma + 5 tekrar, medyan. Sonuç ../sonuc/olcumler.csv'ye eklenir.
# Kullanım:  make veri ref && ./olcum.sh          (makinede başka iş çalışmamalıdır)
set -euo pipefail
cd "$(dirname "$0")"
export BENCH_CSV=${BENCH_CSV:-../sonuc/olcumler.csv} OMP_PLACES=cores OMP_PROC_BIND=close
mkdir -p "$(dirname "$BENCH_CSV")"
CIKTI=$(mktemp -d); trap 'rm -rf "$CIKTI"' EXIT
PMAKS=${PMAKS:-$(nproc)}
GIRDILER="G1-ffi G2-karisik G3-uzun"

PLER=1; for ((p = 2; p < PMAKS; p *= 2)); do PLER+=" $p"; done
[ "$PMAKS" -gt 1 ] && PLER+=" $PMAKS"

olc() {   # olc <program> <girdi> <p>
    OMP_NUM_THREADS=$3 "$1" -i "$2.lcb" -o "$CIKTI/a.csv" --olc --ref "$2_seri.csv" 2>/dev/null
}

make -s bls_seri bls_paralel stratejiler
for g in $GIRDILER; do
    olc ./bls_seri $g 1
    for p in $PLER; do
        for y in dis_static dis_dinamik ic gorev_simd; do olc ./bls_p_$y $g $p; done
    done
    for y in dis_guided dis_lpt icice gorev; do olc ./bls_p_$y $g "$PMAKS"; done
done
for p in $PLER; do [ "$p" -gt 1 ] && olc ./bls_p_ic_detrend G3-uzun $p; done

# Derleyici ekseni: aynı kaynak Clang (libomp) ile
if command -v clang >/dev/null; then
    B="-O3 -march=native -fopenmp -I../ortak"
    clang $B -w bls_seri.c -o "$CIKTI/seri_clang" -lm
    clang $B -w -DYONTEM_ADI='"gorev_simd"' bls_paralel.c -o "$CIKTI/gorev_clang" -lm
    for g in $GIRDILER; do
        olc "$CIKTI/seri_clang" $g 1
        for p in $PLER; do olc "$CIKTI/gorev_clang" $g $p; done
    done
fi

# D kümesi ve gerçek dilim, son strateji, p = PMAKS
export OMP_NUM_THREADS=$PMAKS
./bls_paralel -i D-dogrulama.lcb -o ../sonuc/D_adaylar.csv --olc
[ -f prova_grup04.lcb ] && ./bls_paralel -i prova_grup04.lcb -o ../sonuc/prova_grup04.csv --olc
[ -f grup04.lcb ] && ./bls_paralel -i grup04.lcb -o ../sonuc/adaylar_grup04_s61.csv --olc
