/* bls_paralel.c — TESS ışık eğrilerinde BLS geçiş araması, OpenMP sürümü (Grup 04).
 * Seri referans bls_seri.c ile aynı sonucu (aynı SR spektrumunu, bit düzeyinde) üretir.
 *
 * Tek kaynak, birden çok strateji. Derlerken -DSTRATEJI=... ile seçilir:
 *   DIS_STATIC, DIS_DINAMIK, DIS_GUIDED   Z1: yalnız yıldız döngüsü paralel
 *   DIS_LPT                               İ2: yıldızlar azalan maliyetle, dynamic,1
 *   IC                                    Z2: yalnız periyot döngüsü paralel
 *   IC_DETREND                            İ4: IC + detrend ve spektrum düzeltme de paralel
 *   ICICE                                 Z4 seçeneği: iki düzeyli parallel for (sabit bölüşüm)
 *   GOREV                                 Z4 kararı: LPT'li dış döngü + yıldız içinde taskloop (varsayılan)
 * -DHIZLI=0 seri koddaki çekirdeği, -DHIZLI=1 (varsayılan) simd'li çekirdeği (İ1) kullanır.
 *
 * Derleme: make bls_paralel      (tüm stratejiler: make stratejiler)
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#include "bench.h"

/* Stratejiler */
#define DIS_STATIC  1
#define DIS_DINAMIK 2
#define DIS_GUIDED  3
#define DIS_LPT     4
#define IC          5
#define IC_DETREND  6
#define ICICE       7
#define GOREV       8
#ifndef STRATEJI
#define STRATEJI GOREV
#endif
#ifndef HIZLI
#define HIZLI 1
#endif
#ifndef YONTEM_ADI
#define YONTEM_ADI "gorev_simd"
#endif
#ifndef CHUNK
#define CHUNK 32                /* periyot döngüsünde bir parça (Z2) */
#endif

/* ------------------------------------------------------------------ veri yapıları */
typedef struct {
    int64_t tic;
    int32_t sektor, n;
    double *t;      /* BTJD, gün */
    float *f;       /* normalize akı */
} Yildiz;

#define MAX_SURE 16
#define SPEKTRUM_YARIM 250      /* spektrum düzeltme penceresi: ±250 frekans */
#define SPEKTRUM_ADIM 16        /* medyan her 16 frekansta bir hesaplanır */
typedef struct {
    double pmin, pmax;          /* gün */
    double kutu_gun;            /* faz kutusu genişliği (gün) */
    double detrend_gun;         /* kayan medyan penceresi (gün) */
    double onbin_gun;           /* 0: önceden binleme yok */
    double qmax;                /* en büyük süre / periyot oranı */
    int nsure;
    int kutu_sure[MAX_SURE];    /* süreler, kutu sayısı olarak */
} Ayar;

typedef struct {
    int64_t tic;
    int sektor, n, n_kullanilan, n_periyot, n_gecis;
    double periyot, t0, sure_saat, derinlik_ppm, snr, sde, sr;
    double derinlik_tek_ppm, derinlik_cift_ppm, ikincil_ppm;
} Aday;

/* ------------------------------------------------------------------ paket okuma */
static Yildiz *paket_oku(const char *yol, int *m_out)
{
    FILE *fp = fopen(yol, "rb");
    if (!fp) { perror(yol); exit(1); }
    char sihir[8]; uint32_t m, rez;
    if (fread(sihir, 1, 8, fp) != 8 || memcmp(sihir, "TESSLCB1", 8) != 0) {
        fprintf(stderr, "%s: TESSLCB1 paketi değil\n", yol); exit(1);
    }
    if (fread(&m, 4, 1, fp) != 1 || fread(&rez, 4, 1, fp) != 1) { fprintf(stderr, "başlık okunamadı\n"); exit(1); }
    Yildiz *y = calloc(m, sizeof *y);
    for (uint32_t k = 0; k < m; k++) {
        if (fread(&y[k].tic, 8, 1, fp) != 1 || fread(&y[k].sektor, 4, 1, fp) != 1 ||
            fread(&y[k].n, 4, 1, fp) != 1) { fprintf(stderr, "yıldız %u başlığı okunamadı\n", k); exit(1); }
        y[k].t = malloc((size_t)y[k].n * sizeof(double));
        y[k].f = malloc((size_t)y[k].n * sizeof(float));
        if (fread(y[k].t, sizeof(double), y[k].n, fp) != (size_t)y[k].n ||
            fread(y[k].f, sizeof(float), y[k].n, fp) != (size_t)y[k].n) {
            fprintf(stderr, "yıldız %u verisi eksik\n", k); exit(1);
        }
    }
    fclose(fp);
    *m_out = (int)m;
    return y;
}

/* ------------------------------------------------------------------ detrend */
static float secim(float *a, int n, int k)   /* quickselect: a[] karışır, k. küçük eleman */
{
    int lo = 0, hi = n - 1;
    while (lo < hi) {
        float p = a[(lo + hi) / 2];
        int i = lo, j = hi;
        while (i <= j) {
            while (a[i] < p) i++;
            while (a[j] > p) j--;
            if (i <= j) { float s = a[i]; a[i] = a[j]; a[j] = s; i++; j--; }
        }
        if (k <= j) hi = j; else if (k >= i) lo = i; else return a[k];
    }
    return a[k];
}

static double secim_d(double *a, int n, int k)   /* secim()'in double sürümü */
{
    int lo = 0, hi = n - 1;
    while (lo < hi) {
        double p = a[(lo + hi) / 2];
        int i = lo, j = hi;
        while (i <= j) {
            while (a[i] < p) i++;
            while (a[j] > p) j--;
            if (i <= j) { double s = a[i]; a[i] = a[j]; a[j] = s; i++; j--; }
        }
        if (k <= j) hi = j; else if (k >= i) lo = i; else return a[k];
    }
    return a[k];
}

/* Bir yıldızın iç döngülerinin nasıl koşacağı */
typedef enum { K_SERI, K_FOR, K_GOREV } Kip;

/* 0..nblok-1 bloklarını seçilen kipte çalıştırır. Üç kip de aynı blok fonksiyonunu çağırır;
 * bloklar birbirinden bağımsızdır, sonuç kipten etkilenmez.
 *
 * K_GOREV: her blok için ayrı görev açılmaz. libgomp, kuyruktaki görev sayısı 64 * p'yi aşacaksa
 * taskloop'un bütün görevlerini üreten thread'de seri çalıştırır (G3'te ~400 parça, p = 4'te sınır
 * 256: ilk sürüm hiç hızlanmadı). Bunun yerine p yardımcı görev açılır; her yardımcı, ortak
 * sayaçtan sıradaki bloğu çeker. Boşta kalan thread kuyruktan bir yardımcı alarak yıldıza katılır. */
typedef void (*BlokFn)(void *veri, int blok, void *ozel);
static void blok_kos(Kip kip, int nblok, BlokFn fn, void *veri,
                     void *(*ac)(const void *), void (*kapat)(void *))
{
    if (kip == K_FOR) {
        #pragma omp parallel
        {
            void *ozel = ac ? ac(veri) : NULL;         /* paralel bölgenin içinde: thread'e özel */
            #pragma omp for schedule(dynamic, 1)
            for (int b = 0; b < nblok; b++) fn(veri, b, ozel);
            if (kapat) kapat(ozel);
        }
    } else if (kip == K_GOREV) {
        int sayac = 0;
        const int p = omp_get_num_threads(), nyardimci = p < nblok ? p : nblok;
        #pragma omp taskloop grainsize(1) shared(sayac) firstprivate(fn, veri, nblok, ac, kapat)
        for (int y = 0; y < nyardimci; y++) {
            void *ozel = NULL;
            for (;;) {
                int b;
                #pragma omp atomic capture
                b = sayac++;
                if (b >= nblok) break;
                if (ac && !ozel) ozel = ac(veri);
                fn(veri, b, ozel);
            }
            if (ozel) kapat(ozel);
        }
    } else {
        void *ozel = ac ? ac(veri) : NULL;
        for (int b = 0; b < nblok; b++) fn(veri, b, ozel);
        if (kapat) kapat(ozel);
    }
}

/* ------------------------------------------------------------------ detrend [İ4] */
#define DETREND_BLOK 1024
typedef struct { const Yildiz *y; double W; float *v; } DetrendIs;

#if HIZLI
/* Sıralı dizide v'den küçük eleman sayısı (ikili arama). */
static int alt_sinir(const float *a, int n, float v)
{
    int lo = 0;
    while (n > 0) { int h = n / 2; if (a[lo + h] < v) { lo += h + 1; n -= h + 1; } else n = h; }
    return lo;
}
static int cmp_float(const void *a, const void *b)
{
    float x = *(const float *)a, y = *(const float *)b;
    return (x > y) - (x < y);
}
#endif

/* v[i] = f[i] / medyan(pencere) - 1. Her blok kendi [lo, hi) penceresini kurar; böylece seri
 * koddaki iki işaretçinin döngüler arası bağımlılığı blok sınırında kesilir. */
static void detrend_blok(void *arg, int blok, void *ozel)
{
    (void)ozel;
    const DetrendIs *d = arg;
    const double *t = d->y->t;
    const float *f = d->y->f;
    const int n = d->y->n, i0 = blok * DETREND_BLOK;
    const int i1 = i0 + DETREND_BLOK < n ? i0 + DETREND_BLOK : n;
    float *w = malloc((size_t)(n + 1) * sizeof(float));
    int lo = 0, hi;
    while (t[lo] < t[i0] - 0.5 * d->W) lo++;
    hi = lo;
#if HIZLI
    /* Pencere sıralı tutulur: giren nokta araya eklenir, çıkan nokta silinir. Medyan w[boy/2]
     * olarak okunur ve seri koddaki seçimle (secim) aynı elemandır. */
    int boy = 0;
    while (hi < n && t[hi] <= t[i0] + 0.5 * d->W) w[boy++] = f[hi++];
    qsort(w, (size_t)boy, sizeof(float), cmp_float);
    for (int i = i0; i < i1; i++) {
        while (hi < n && t[hi] <= t[i] + 0.5 * d->W) {
            int q = alt_sinir(w, boy, f[hi]);
            memmove(w + q + 1, w + q, (size_t)(boy - q) * sizeof(float));
            w[q] = f[hi++]; boy++;
        }
        while (t[lo] < t[i] - 0.5 * d->W) {
            int q = alt_sinir(w, boy, f[lo++]);
            memmove(w + q, w + q + 1, (size_t)(boy - q - 1) * sizeof(float));
            boy--;
        }
        d->v[i] = f[i] / w[boy / 2] - 1.0f;
    }
#else
    for (int i = i0; i < i1; i++) {
        while (t[lo] < t[i] - 0.5 * d->W) lo++;
        while (hi < n && t[hi] <= t[i] + 0.5 * d->W) hi++;
        memcpy(w, f + lo, (size_t)(hi - lo) * sizeof(float));
        d->v[i] = f[i] / secim(w, hi - lo, (hi - lo) / 2) - 1.0f;
    }
#endif
    free(w);
}

/* Kayan medyanla normalize eder, parlamaları atar, ortalamayı sıfırlar. Medyanlar bloklar
 * hâlinde hesaplanır; sıkıştırma (m++, k++) sıralıdır ve O(n)'dir. */
static int detrend(const Yildiz *y, double W, double *tt, float *x, Kip kip)
{
    int n = y->n, m = 0;
    float *tampon = malloc((size_t)n * sizeof(float));
    DetrendIs d = { y, W, tampon };
    blok_kos(kip, (n - 1) / DETREND_BLOK + 1, detrend_blok, &d, NULL, NULL);
    for (int i = 0; i < n; i++)
        if (isfinite(tampon[i])) { tt[m] = y->t[i]; x[m] = tampon[i]; m++; }
    /* Yukarı yönlü aykırı değerler (parlama): 4 × 1,4826 × MAD üstü atılır. */
    for (int i = 0; i < m; i++) tampon[i] = fabsf(x[i]);
    float sig = 1.4826f * secim(tampon, m, m / 2);
    int k = 0;
    double toplam = 0.0;
    for (int i = 0; i < m; i++)
        if (x[i] < 4.0f * sig) { tt[k] = tt[i]; x[k] = x[i]; toplam += x[i]; k++; }
    float ort = (float)(toplam / k);
    for (int i = 0; i < k; i++) x[i] -= ort;
    free(tampon);
    return k;
}

/* Ardışık noktaları genişliği b gün olan zaman kutularında ortalar (yerinde). */
static int onbin(double *tt, float *x, int m, double b)
{
    int k = 0, i = 0;
    while (i < m) {
        double bas = tt[i], st = 0.0, sx = 0.0;
        int c = 0;
        while (i < m && tt[i] < bas + b) { st += tt[i]; sx += x[i]; c++; i++; }
        tt[k] = st / c; x[k] = (float)(sx / c); k++;
    }
    return k;
}

/* ------------------------------------------------------------------ BLS çekirdeği */
/* Thread'e özel çalışma alanı. Her thread kendi tamponunu kendisi ayırır (ilk dokunma) ve
 * 64 baytlık hizalama sayesinde iki thread'in tamponu aynı önbellek satırına düşmez. */
typedef struct { double *S, *C; } Tampon;

static void *hizali(size_t bayt)
{
    void *p = aligned_alloc(64, (bayt + 127) / 64 * 64);
    if (!p) { perror("aligned_alloc"); exit(1); }
    return p;
}
static Tampon tampon_ac(int nkutu)
{
    return (Tampon){ hizali((size_t)nkutu * sizeof(double)), hizali((size_t)nkutu * sizeof(double)) };
}
static void tampon_kapat(Tampon *t) { free(t->S); free(t->C); }

/* Detrend edilmiş eğri. dt[i] = tt[i] - tt[0]. X[i] = x[0] + ... + x[i-1]; yalnız önek toplamları
 * kesinse dolu, değilse NULL. */
typedef struct { const double *dt; const float *x; const double *X; int m; } Egri;

/* Frekans ızgarası: f_k = fmin * (1 + eps)^k, eps = kutu / (2 T). Faz kayması tüm taban
 * boyunca yarım kutuyu geçmez. Her f_k doğrudan k'dan hesaplanır (bağımlılık yok). */
static int izgara(const Ayar *a, double taban, double *fmin, double *lnadim)
{
    double pmax = a->pmax < 0.5 * taban ? a->pmax : 0.5 * taban;
    *fmin = 1.0 / pmax;
    *lnadim = log1p(0.5 * a->kutu_gun / taban);
    return (int)floor(log((1.0 / a->pmin) / *fmin) / *lnadim) + 1;
}

/* x'lerin tüm kısmi toplamları double'da yuvarlamasız mı? Her x bir float'tır, yani 2^e'nin tam
 * katıdır; en küçük e bulunur. 2^e'nin katları, mutlak değer 2^(53+e)'yi aşmadıkça double'da
 * yuvarlamasız toplanır. Herhangi bir alt kümenin toplamı en çok max(artılar, eksiler) kadardır;
 * halka sarması buna en çok bir tam toplam (|artılar - eksiler|) ekler.
 * Koşul sağlanıyorsa toplama sırası sonucu değiştirmez ve X[i1] - X[i0], noktaları seri koddaki
 * gibi tek tek toplamayla bit düzeyinde aynıdır. Sağlanmıyorsa noktalar tek tek toplanır. */
static int toplam_kesin(const float *x, int m)
{
    int en_kucuk = 1000;
    double arti = 0.0, eksi = 0.0;
    for (int i = 0; i < m; i++) {
        if (x[i] == 0.0f) continue;
        int e;
        int32_t tam = (int32_t)ldexpf(frexpf(fabsf(x[i]), &e), 24);    /* 24 bitlik mantis */
        e += __builtin_ctz((unsigned)tam) - 24;
        if (e < en_kucuk) en_kucuk = e;
        if (x[i] > 0) arti += x[i]; else eksi -= x[i];
    }
    double sinir = fmax(arti, eksi) + fabs(arti - eksi);
    return 1.001 * sinir < ldexp(1.0, 53 + en_kucuk);
}

#define KATLA_BLOK 1024
/* Tek periyot için BLS: en iyi güç (s^2 / (r (N - r))), başlangıç kutusu ve süre indeksi. */
static double bls_periyot(const Egri *g, double P, const Ayar *a,
                          Tampon *tb, int *j_en, int *d_en, double *s_en, double *r_en)
{
    const double *dt = g->dt;
    const float *x = g->x;
    const int m = g->m;
    const double f = 1.0 / P, nbf = P / a->kutu_gun;
    const int nb = (int)ceil(nbf);
    const int kmax = a->kutu_sure[a->nsure - 1];
    double *S = tb->S, *C = tb->C;
    memset(S, 0, (size_t)(nb + kmax + 1) * sizeof(double));
    memset(C, 0, (size_t)(nb + kmax + 1) * sizeof(double));

#if HIZLI
    /* [İ1] Noktalar KATLA_BLOK'luk bloklar hâlinde işlenir; ara diziler L1 önbellekte kalır. */
    for (int i0 = 0; i0 < m; i0 += KATLA_BLOK) {
        const int w = m - i0 < KATLA_BLOK ? m - i0 : KATLA_BLOK;
        const double *restrict v = dt + i0;
        int32_t kutu[KATLA_BLOK];
        /* Birinci döngü: kutu indeksi, vektörleşir. u >= 0 olduğundan floor(u) = (double)(int)u;
         * GCC floor'u -O3'te bu döngüde vektörleştirmediği için tam sayıya kesme kullanılır. */
        #pragma omp simd
        for (int i = 0; i < w; i++) {
            double u = v[i] * f;
            u -= (double)(int)u;
            int b = (int)(u * nbf);
            kutu[i] = b >= nb ? nb - 1 : b;
        }
        /* İkinci döngü: saçılımlı toplama. Aynı kutuya art arda yazıldığı için vektörleşmez. */
        if (g->X) {
            /* Zaman sıralı olduğundan ardışık noktalar aynı kutuya düşer (2 dk kadansta ~7).
             * Kutunun değiştiği yerler dallanmasız bulunur; her öbek, önek toplamı farkıyla
             * tek seferde eklenir. */
            const double *X = g->X + i0;
            int32_t sinir[KATLA_BLOK + 1];
            int ns = 0;
            for (int i = 1; i < w; i++) { sinir[ns] = i; ns += kutu[i] != kutu[i - 1]; }
            sinir[ns++] = w;
            for (int q = 0, bas = 0; q < ns; q++) {
                int son = sinir[q], b = kutu[bas];
                S[b + 1] += X[son] - X[bas];
                C[b + 1] += (double)(son - bas);
                bas = son;
            }
        } else {
            for (int i = 0; i < w; i++) { S[kutu[i] + 1] += x[i0 + i]; C[kutu[i] + 1] += 1.0; }
        }
    }
#else
    for (int i = 0; i < m; i++) {
        double u = dt[i] * f;
        u -= floor(u);
        int b = (int)(u * nbf);
        if (b >= nb) b = nb - 1;
        S[b + 1] += x[i];
        C[b + 1] += 1.0;
    }
#endif
    /* Halka sarması için ilk kmax kutuyu sona kopyala, sonra önek toplamı al. */
    for (int b = 0; b < kmax; b++) { S[nb + 1 + b] = S[1 + b]; C[nb + 1 + b] = C[1 + b]; }
    for (int b = 1; b <= nb + kmax; b++) { S[b] += S[b - 1]; C[b] += C[b - 1]; }

    const double N = (double)m;
    double en = 0.0;
    *j_en = -1;
    for (int d = 0; d < a->nsure; d++) {
        int k = a->kutu_sure[d];
        if (k > a->qmax * nb) break;
#if HIZLI
        /* [İ1] 64'lük blokta "eldeki en iyiyi geçen var mı?" dallanmasız ve vektörel sorulur.
         * Çoğu blokta yoktur. Varsa yalnız o blok seri kodun döngüsüyle taranır; bu nedenle
         * bulunan en iyi değer ve eşitlikte seçilen j seri sürümle aynıdır. */
        for (int j0 = 0; j0 < nb; j0 += 64) {
            const int j1 = j0 + 64 < nb ? j0 + 64 : nb;
            int var = 0;
            #pragma omp simd reduction(|:var)
            for (int j = j0; j < j1; j++) {
                double s = S[j + k] - S[j], r = C[j + k] - C[j];
                var |= (s < 0.0) & (r >= 3.0) & (r < N) & (s * s > en * (r * (N - r)));
            }
            if (!var) continue;
#else
        {
            const int j0 = 0, j1 = nb;
#endif
            for (int j = j0; j < j1; j++) {
                double s = S[j + k] - S[j], r = C[j + k] - C[j];
                if (s < 0.0 && r >= 3.0 && r < N) {
                    double q = r * (N - r);              /* bölme yalnız iyileşmede */
                    if (s * s > en * q) { en = s * s / q; *j_en = j; *d_en = d; *s_en = s; *r_en = r; }
                }
            }
        }
    }
    return en;
}

/* Bulunan en iyi (P, t0, süre) için aday özelliklerini hesaplar. */
static void ozellikler(const double *tt, const float *x, int m, Aday *c)
{
    const double P = c->periyot, yarim = 0.5 * c->sure_saat / 24.0;
    double sic = 0, sdis = 0, sdis2 = 0, stek = 0, scift = 0, s2 = 0;
    int nic = 0, ndis = 0, ntek = 0, ncift = 0, n2 = 0;
    int nep = (int)((tt[m - 1] - c->t0) / P) + 3;
    char *gor = calloc((size_t)nep + 2, 1);
    for (int i = 0; i < m; i++) {
        double dt = tt[i] - c->t0 + 0.5 * P;
        double ep = floor(dt / P);
        double ph = dt - ep * P - 0.5 * P;              /* geçiş merkezine uzaklık */
        if (fabs(ph) < yarim) {
            sic += x[i]; nic++;
            int e = (int)ep + 1;
            if (e >= 0 && e < nep + 2) gor[e] = 1;
            if (((long)ep) & 1) { stek += x[i]; ntek++; } else { scift += x[i]; ncift++; }
        } else {
            sdis += x[i]; sdis2 += (double)x[i] * x[i]; ndis++;
            if (fabs(fabs(ph) - 0.5 * P) < yarim) { s2 += x[i]; n2++; }
        }
    }
    double odis = ndis ? sdis / ndis : 0.0;
    double sig = ndis > 1 ? sqrt(fmax(sdis2 / ndis - odis * odis, 0.0)) : 1.0;
    double derin = nic ? odis - sic / nic : 0.0;
    c->derinlik_ppm = 1e6 * derin;
    c->snr = (nic && sig > 0) ? derin / sig * sqrt((double)nic) : 0.0;
    c->derinlik_tek_ppm = ntek ? 1e6 * (odis - stek / ntek) : NAN;
    c->derinlik_cift_ppm = ncift ? 1e6 * (odis - scift / ncift) : NAN;
    c->ikincil_ppm = n2 ? 1e6 * (odis - s2 / n2) : NAN;
    c->n_gecis = 0;
    for (int e = 0; e < nep + 2; e++) c->n_gecis += gor[e];
    free(gor);
}

/* ------------------------------------------------------------------ iç döngüler */
/* Periyot döngüsü [Z2]: sr[k] her k için bağımsızdır. */
typedef struct {
    const Egri *g; const Ayar *a;
    double fmin, lnadim, *sr;
    int nf, nkutu, kopyala;
} PeriyotIs;

/* Thread'in periyot döngüsündeki özel alanı: kutu tamponları ve eğrinin kopyası. Eğri yalnız
 * okunur, yani kopya doğruluk için gerekmez; ama her periyotta baştan sona okunduğu için thread'in
 * kendi ayırdığı bellekte durması ölçümde belirgin kazanç sağlamıştır (bkz. RAPOR.md, bölüm 7). */
typedef struct { Tampon tb; Egri g; double *kopya; } Calisma;

static void *periyot_ac(const void *arg)
{
    const PeriyotIs *p = arg;
    Calisma *c = malloc(sizeof *c);
    c->tb = tampon_ac(p->nkutu);
    c->g = *p->g;
    c->kopya = NULL;
    if (p->kopyala) {
        const size_t m = (size_t)p->g->m;
        double *dt = c->kopya = hizali((3 * m + 1) * sizeof(double));      /* dt, X, x */
        c->g.dt = memcpy(dt, p->g->dt, m * sizeof(double));
        if (p->g->X) c->g.X = memcpy(dt + m, p->g->X, (m + 1) * sizeof(double));
        c->g.x = memcpy(dt + 2 * m + 1, p->g->x, m * sizeof(float));
    }
    return c;
}
static void periyot_kapat(void *arg)
{
    Calisma *c = arg;
    tampon_kapat(&c->tb); free(c->kopya); free(c);
}
static void periyot_blok(void *arg, int blok, void *ozel)
{
    const PeriyotIs *p = arg;
    Calisma *c = ozel;
    const int k1 = (blok + 1) * CHUNK < p->nf ? (blok + 1) * CHUNK : p->nf;
    for (int k = blok * CHUNK; k < k1; k++) {
        double P = 1.0 / (p->fmin * exp(k * p->lnadim));
        int j, d; double s, r;
        p->sr[k] = sqrt(bls_periyot(&c->g, P, p->a, &c->tb, &j, &d, &s, &r));
    }
}

/* Spektrum düzeltme medyanları: her SPEKTRUM_ADIM frekansta bir, ±SPEKTRUM_YARIM komşu. */
#define MEDYAN_BLOK 64
typedef struct { const double *sr; double *med; int nf, na; } MedyanIs;

static void medyan_blok(void *arg, int blok, void *ozel)
{
    (void)ozel;
    const MedyanIs *w = arg;
    double tp[2 * SPEKTRUM_YARIM + 1];             /* yığında: thread'e özel */
    int q1 = (blok + 1) * MEDYAN_BLOK;
    for (int q = blok * MEDYAN_BLOK; q < q1 && q < w->na; q++) {
        int k = q * SPEKTRUM_ADIM;
        int lo = k - SPEKTRUM_YARIM < 0 ? 0 : k - SPEKTRUM_YARIM;
        int hi = k + SPEKTRUM_YARIM >= w->nf ? w->nf - 1 : k + SPEKTRUM_YARIM;
        memcpy(tp, w->sr + lo, (size_t)(hi - lo + 1) * sizeof(double));
        w->med[q] = secim_d(tp, hi - lo + 1, (hi - lo + 1) / 2);
    }
}

/* argmax indirgemesi [Z3]: (değer, indeks) çifti. Eşit değerde küçük indeks kazanır; bu kural
 * olmadan sonuç, parçaların birleşme sırasına bağlı kalırdı. */
typedef struct { double deger; int k; } EnIyi;
static inline EnIyi en_iyi(EnIyi a, EnIyi b)
{
    return (b.deger > a.deger || (b.deger == a.deger && b.k < a.k)) ? b : a;
}
#pragma omp declare reduction(argmaks : EnIyi : omp_out = en_iyi(omp_out, omp_in)) \
    initializer(omp_priv = (EnIyi){ -HUGE_VAL, INT32_MAX })

static EnIyi spektrum_ozeti(const double *srd, int nf, Kip kip, double *top, double *top2)
{
    double t1 = 0.0, t2 = 0.0;
    EnIyi en = { -HUGE_VAL, INT32_MAX };
    if (kip == K_FOR) {
        #pragma omp parallel for schedule(static) reduction(+ : t1, t2) reduction(argmaks : en)
        for (int k = 0; k < nf; k++) {
            t1 += srd[k]; t2 += srd[k] * srd[k];
            en = en_iyi(en, (EnIyi){ srd[k], k });
        }
    } else {
        /* ~17.000 elemanlık bu döngü mikrosaniyeler sürer; görev açmak döngünün kendisinden
         * pahalı olduğu için görevli stratejide de yıldızın kendi görevi içinde koşar. */
        for (int k = 0; k < nf; k++) {
            t1 += srd[k]; t2 += srd[k] * srd[k];
            en = en_iyi(en, (EnIyi){ srd[k], k });
        }
    }
    *top = t1; *top2 = t2;
    return en;
}

/* Tek yıldızın tüm işi: detrend + BLS + aday özellikleri.
 * kip: periyot döngüsü ve indirgeme; kip_yan: detrend ve spektrum medyanları [İ4]. */
static void yildiz_ara(const Yildiz *y, const Ayar *a, Aday *c, Kip kip, Kip kip_yan)
{
    double *tt = malloc((size_t)y->n * sizeof(double));
    float *x = malloc((size_t)y->n * sizeof(float));
    int m = detrend(y, a->detrend_gun, tt, x, kip_yan);
    if (a->onbin_gun > 0) m = onbin(tt, x, m, a->onbin_gun);

    memset(c, 0, sizeof *c);
    c->tic = y->tic; c->sektor = y->sektor; c->n = y->n; c->n_kullanilan = m;

    /* Öbekleme ancak kutu başına ortalama 2'den çok nokta varsa kazandırır; 10 ve 30 dk kadanslı
     * eğrilerde neredeyse her nokta ayrı kutudadır ve doğrudan toplama daha hızlıdır. */
    double *X = NULL;
    if (HIZLI && m > 2.0 * (tt[m - 1] - tt[0]) / a->kutu_gun && toplam_kesin(x, m)) {
        X = malloc((size_t)(m + 1) * sizeof(double));
        X[0] = 0.0;
        for (int i = 0; i < m; i++) X[i + 1] = X[i] + x[i];
    }
    double *dt = malloc((size_t)m * sizeof(double));
    for (int i = 0; i < m; i++) dt[i] = tt[i] - tt[0];
    const Egri g = { dt, x, X, m };

    PeriyotIs p = { .g = &g, .a = a, .kopyala = kip != K_SERI };
    double taban = tt[m - 1] - tt[0];
    const int nf = p.nf = izgara(a, taban, &p.fmin, &p.lnadim);
    p.nkutu = (int)ceil(1.0 / p.fmin / a->kutu_gun) + 1 + a->kutu_sure[a->nsure - 1] + 2;
    double *sr = p.sr = malloc((size_t)nf * sizeof(double));
    blok_kos(kip, (nf - 1) / CHUNK + 1, periyot_blok, &p, periyot_ac, periyot_kapat);

    int na = (nf - 1) / SPEKTRUM_ADIM + 1;
    double *med = malloc((size_t)na * sizeof(double));
    double *srd = malloc((size_t)nf * sizeof(double));
    MedyanIs mi = { sr, med, nf, na };
    blok_kos(kip_yan, (na - 1) / MEDYAN_BLOK + 1, medyan_blok, &mi, NULL, NULL);
    for (int k = 0; k < nf; k++) {
        int q = k / SPEKTRUM_ADIM;
        double w = (double)(k - q * SPEKTRUM_ADIM) / SPEKTRUM_ADIM;
        srd[k] = sr[k] - (q + 1 < na ? (1.0 - w) * med[q] + w * med[q + 1] : med[q]);
    }

    double top, top2;
    const int k_en = spektrum_ozeti(srd, nf, kip, &top, &top2).k;
    double ort = top / nf, std = sqrt(fmax(top2 / nf - ort * ort, 1e-30));

    double P = 1.0 / (p.fmin * exp(k_en * p.lnadim));
    int j, d; double s, r;
    Tampon tb = tampon_ac(p.nkutu);
    bls_periyot(&g, P, a, &tb, &j, &d, &s, &r);
    tampon_kapat(&tb);
    if (j < 0) { j = 0; d = 0; }                     /* geçerli kutu yok (çok kısa eğri) */
    int kk = a->kutu_sure[d];
    c->periyot = P;
    c->sure_saat = kk * a->kutu_gun * 24.0;
    c->t0 = tt[0] + (j + 0.5 * kk) * a->kutu_gun;
    c->sr = sr[k_en];
    c->sde = (srd[k_en] - ort) / std;
    c->n_periyot = nf;
    ozellikler(tt, x, m, c);

    free(med); free(sr); free(srd); free(X); free(dt); free(tt); free(x);
}

/* ------------------------------------------------------------------ tüm paket */
typedef struct { const Yildiz *y; int m; const Ayar *a; Aday *c; } Is;

/* LPT [İ2]: maliyet ~ n × taban (nokta × periyot sayısı), azalan sıra; eşitlikte küçük indeks. */
typedef struct { double maliyet; int k; } Sira;
static int cmp_sira(const void *a, const void *b)
{
    const Sira *x = a, *y = b;
    if (x->maliyet != y->maliyet) return x->maliyet < y->maliyet ? 1 : -1;
    return (x->k > y->k) - (x->k < y->k);
}
static inline Sira *lpt_sirala(const Is *is)
{
    Sira *s = malloc((size_t)is->m * sizeof *s);
    for (int k = 0; k < is->m; k++) {
        const Yildiz *y = &is->y[k];
        s[k] = (Sira){ y->n * (y->t[y->n - 1] - y->t[0]), k };
    }
    qsort(s, (size_t)is->m, sizeof *s, cmp_sira);
    return s;
}

static void hepsini_isle(void *arg)
{
    const Is *is = arg;
    const int m = is->m;

#if STRATEJI == DIS_STATIC || STRATEJI == DIS_DINAMIK || STRATEJI == DIS_GUIDED
#if STRATEJI == DIS_STATIC
    #pragma omp parallel for schedule(static)
#elif STRATEJI == DIS_DINAMIK
    #pragma omp parallel for schedule(dynamic, 1)
#else
    #pragma omp parallel for schedule(guided)
#endif
    for (int k = 0; k < m; k++) yildiz_ara(&is->y[k], is->a, &is->c[k], K_SERI, K_SERI);

#elif STRATEJI == DIS_LPT
    Sira *s = lpt_sirala(is);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int q = 0; q < m; q++)
        yildiz_ara(&is->y[s[q].k], is->a, &is->c[s[q].k], K_SERI, K_SERI);
    free(s);

#elif STRATEJI == IC || STRATEJI == IC_DETREND
    for (int k = 0; k < m; k++)
        yildiz_ara(&is->y[k], is->a, &is->c[k], K_FOR, STRATEJI == IC ? K_SERI : K_FOR);

#elif STRATEJI == ICICE
    /* Thread'ler baştan bölünür: p_dis yıldız aynı anda, her birine p / p_dis thread.
     * p_dis * p_ic <= p olduğu için aşırı abonelik oluşmaz, ama bölüşüm sabittir. */
    const int p = omp_get_max_threads();
    int p_dis = (p + 1) / 2;
    if (p_dis > m) p_dis = m;
    const int p_ic = p / p_dis;
    const int eski = omp_get_max_active_levels();
    omp_set_max_active_levels(2);
    Sira *s = lpt_sirala(is);
    #pragma omp parallel num_threads(p_dis)
    {
        omp_set_num_threads(p_ic);                 /* yalnız bu thread'in iç bölgelerini etkiler */
        #pragma omp for schedule(dynamic, 1)
        for (int q = 0; q < m; q++)
            yildiz_ara(&is->y[s[q].k], is->a, &is->c[s[q].k], K_FOR, K_FOR);
    }
    free(s);
    omp_set_max_active_levels(eski);

#elif STRATEJI == GOREV
    /* [Z4] Yıldızlar LPT sırasıyla dağıtılır; her yıldızın içi taskloop'tur (blok_kos). Yıldızı
     * kalmayan thread, bölge sonundaki örtük bariyerde beklerken süren yıldızların yardımcı
     * görevlerini çalıştırır. Tek takım vardır, aşırı abonelik oluşmaz. */
    Sira *s = lpt_sirala(is);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int q = 0; q < m; q++)
        yildiz_ara(&is->y[s[q].k], is->a, &is->c[s[q].k], K_GOREV, K_GOREV);
    free(s);
#else
#error "Bilinmeyen STRATEJI"
#endif
}

/* ------------------------------------------------------------------ çıktı ve karşılaştırma */
static void csv_yaz(const char *yol, const Aday *c, int m)
{
    FILE *fp = fopen(yol, "w");
    if (!fp) { perror(yol); exit(1); }
    fprintf(fp, "tic,sektor,n,n_kullanilan,n_periyot,periyot_g,t0_btjd,sure_saat,derinlik_ppm,snr,sde,sr,"
                "n_gecis,derinlik_tek_ppm,derinlik_cift_ppm,ikincil_ppm\n");
    for (int k = 0; k < m; k++)
        fprintf(fp, "%lld,%d,%d,%d,%d,%.7f,%.5f,%.2f,%.1f,%.2f,%.4f,%.9g,%d,%.1f,%.1f,%.1f\n",
                (long long)c[k].tic, c[k].sektor, c[k].n, c[k].n_kullanilan, c[k].n_periyot,
                c[k].periyot, c[k].t0, c[k].sure_saat, c[k].derinlik_ppm, c[k].snr, c[k].sde, c[k].sr,
                c[k].n_gecis, c[k].derinlik_tek_ppm, c[k].derinlik_cift_ppm, c[k].ikincil_ppm);
    fclose(fp);
}

/* Referans CSV ile karşılaştırma. Aynı yıldız için: periyot göreli farkı < 1e-6 ya da
 * (yakın eşitlik durumunda) SR göreli farkı < 1e-9; SDE mutlak farkı < 1e-3. */
static int ref_karsilastir(const char *yol, const Aday *c, int m)
{
    FILE *fp = fopen(yol, "r");
    if (!fp) { perror(yol); return 0; }
    char satir[1024];
    if (!fgets(satir, sizeof satir, fp)) { fclose(fp); return 0; }
    int k = 0, hata = 0;
    while (fgets(satir, sizeof satir, fp) && k < m) {
        long long tic; int sek, n, nk, np; double P, t0, D, dp, snr, sde, sr;
        if (sscanf(satir, "%lld,%d,%d,%d,%d,%lf,%lf,%lf,%lf,%lf,%lf,%lf", &tic, &sek, &n, &nk, &np,
                   &P, &t0, &D, &dp, &snr, &sde, &sr) != 12) continue;
        const Aday *a = &c[k++];
        int ok = (tic == a->tic) &&
                 (fabs(P - a->periyot) / P < 1e-6 || fabs(sr - a->sr) / sr < 1e-6) &&
                 fabs(sde - a->sde) < 1e-3;
        if (!ok) {
            if (hata < 5) fprintf(stderr, "uyumsuz: TIC %lld ref P=%.6f SDE=%.3f, bu P=%.6f SDE=%.3f\n",
                                  tic, P, sde, a->periyot, a->sde);
            hata++;
        }
    }
    fclose(fp);
    if (k != m) { fprintf(stderr, "referansta %d satır, bu koşuda %d yıldız\n", k, m); return 0; }
    fprintf(stderr, "referansla karşılaştırma: %d/%d yıldız uyumlu\n", m - hata, m);
    return hata == 0;
}

/* ------------------------------------------------------------------ main */
static void kullanim(const char *p)
{
    fprintf(stderr,
        "Kullanım: %s -i paket.lcb -o adaylar.csv [seçenekler]\n"
        "  --pmin G        en kısa periyot, gün (0.5)\n"
        "  --pmax G        en uzun periyot, gün (13; en çok taban/2)\n"
        "  --kutu DK       faz kutusu genişliği, dakika (15)\n"
        "  --detrend G     kayan medyan penceresi, gün (0.75)\n"
        "  --onbin DK      önceden binleme genişliği, dakika (0 = kapalı)\n"
        "  --olc           bench.h ile ölç (1 ısınma + 5 tekrar), BENCH_CSV'ye kaydet\n"
        "  --ref DOSYA     sonucu referans CSV ile karşılaştır (dogru sütunu)\n", p);
    exit(1);
}

int main(int argc, char **argv)
{
    const char *giris = NULL, *cikis = NULL, *ref = NULL;
    int olc = 0;
    Ayar a = { .pmin = 0.5, .pmax = 13.0, .kutu_gun = 15.0 / 1440, .detrend_gun = 0.75,
               .onbin_gun = 0.0, .qmax = 0.15 };
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-i") && i + 1 < argc) giris = argv[++i];
        else if (!strcmp(argv[i], "-o") && i + 1 < argc) cikis = argv[++i];
        else if (!strcmp(argv[i], "--ref") && i + 1 < argc) ref = argv[++i];
        else if (!strcmp(argv[i], "--pmin") && i + 1 < argc) a.pmin = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pmax") && i + 1 < argc) a.pmax = atof(argv[++i]);
        else if (!strcmp(argv[i], "--kutu") && i + 1 < argc) a.kutu_gun = atof(argv[++i]) / 1440;
        else if (!strcmp(argv[i], "--detrend") && i + 1 < argc) a.detrend_gun = atof(argv[++i]);
        else if (!strcmp(argv[i], "--onbin") && i + 1 < argc) a.onbin_gun = atof(argv[++i]) / 1440;
        else if (!strcmp(argv[i], "--olc")) olc = 1;
        else kullanim(argv[0]);
    }
    if (!giris || !cikis) kullanim(argv[0]);

    /* Süre ızgarası: 1, 1,5, 2, 3, 4,5, 6 saat (kutu sayısına yuvarlanır, artan sırada). */
    const double saat[] = { 1.0, 1.5, 2.0, 3.0, 4.5, 6.0 };
    a.nsure = 0;
    for (int d = 0; d < 6; d++) {
        int k = (int)lround(saat[d] / 24.0 / a.kutu_gun);
        if (k < 1) k = 1;
        if (a.nsure == 0 || k > a.kutu_sure[a.nsure - 1]) a.kutu_sure[a.nsure++] = k;
    }

    int m;
    Yildiz *y = paket_oku(giris, &m);
    long long npt = 0;
    for (int k = 0; k < m; k++) npt += y[k].n;
    fprintf(stderr, "%s: %d yıldız, %lld nokta, p = %d\n", giris, m, npt, omp_get_max_threads());

    Aday *c = calloc(m, sizeof *c);
    Is is = { y, m, &a, c };
    double sure;
    if (olc) {
        sure = bench_olc(hepsini_isle, &is);
    } else {
        double t0 = omp_get_wtime();
        hepsini_isle(&is);
        sure = omp_get_wtime() - t0;
    }
    csv_yaz(cikis, c, m);
    int dogru = ref ? ref_karsilastir(ref, c, m) : 1;
    fprintf(stderr, "süre: %.3f s  (%.2f yıldız/s)\n", sure, m / sure);

    if (olc) {
        const char *ad = strrchr(giris, '/');
        ad = ad ? ad + 1 : giris;
        bench_kaydet("kolektif_otegezegen", YONTEM_ADI, ad, sure, "yildiz/s", m / sure, dogru);
    }
    for (int k = 0; k < m; k++) { free(y[k].t); free(y[k].f); }
    free(y); free(c);
    return dogru ? 0 : 2;
}
