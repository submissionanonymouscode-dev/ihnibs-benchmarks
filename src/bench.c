/* usage: ./bench [iterations] [pause_seconds]
   prints median times in ms (single thread) and key / signature sizes.
   pause_seconds = sleep between rows. Save the output to a file for plot.py. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#include "bbs_nibs.h"
#include "bhy.h"
#include "common.h"
#include "ih_nibs.h"

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1e3 + ts.tv_nsec / 1e6;
}

static int cmp_double(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* 3 warm-up runs, then median of iters runs */
#define TIME_MEDIAN(result, iters, stmt)                \
    do {                                                \
        for (int w_ = 0; w_ < 3; w_++) { stmt; }        \
        double *v_ = malloc((iters) * sizeof(double));  \
        for (int k_ = 0; k_ < (iters); k_++) {          \
            double t0_ = now_ms();                      \
            stmt;                                       \
            v_[k_] = now_ms() - t0_;                    \
        }                                               \
        qsort(v_, (iters), sizeof(double), cmp_double); \
        (result) = v_[(iters) / 2];                     \
        free(v_);                                       \
    } while (0)

/* key sizes in bytes (compressed: G1 = 48, G2 = 96, Zp = 32) */
#define ISSUER_PK_BYTES G2_BYTES                     /* X~ */
#define ISSUER_SK_BYTES FR_BYTES                     /* x */
#define BHY_PK_BYTES (3 * G2_BYTES)                  /* (X~, Y~1, Y~2) */
#define BHY_SK_BYTES (3 * FR_BYTES)                  /* (x, y1, y2) */

/* issuer-set sizes for IH-NIBS */
static const size_t NS[] = {1, 2, 4, 8, 16, 32, 64, 128};
#define NUM_NS (sizeof NS / sizeof NS[0])

static volatile int sink;
static int pause_s = 0;

typedef struct {
    char scheme[24], param[16];
    size_t ipk, isk, vk, presig, sig;
} size_row_t;

static size_row_t sizes[32];
static int nsizes = 0;

/* prints one line of the time table and stores its sizes for the size table */
static void row(const char *scheme, const char *param, double keygen, double rkeygen,
                double issue, double obtain, double verify, size_t ipk, size_t isk, size_t vk,
                size_t presig, size_t sig) {
    printf("%-22s %-9s %8.3f %8.3f %8.3f %8.3f %8.3f\n", scheme, param, keygen, rkeygen, issue, obtain, verify);
    fflush(stdout);
    size_row_t *s = &sizes[nsizes++];
    snprintf(s->scheme, sizeof s->scheme, "%s", scheme);
    snprintf(s->param, sizeof s->param, "%s", param);
    s->ipk = ipk;
    s->isk = isk;
    s->vk = vk;
    s->presig = presig;
    s->sig = sig;
    if (pause_s > 0) sleep((unsigned)pause_s);
}

int main(int argc, char **argv) {
    int iters = argc > 1 ? atoi(argv[1]) : 50;
    if (iters < 1) iters = 1;
    pause_s = argc > 2 ? atoi(argv[2]) : 0;
    lib_init();

    /* warm up the CPU for ~2 s */
    {
        params_t pp;
        params_setup(&pp);
        mclBnGT e;
        double t0 = now_ms();
        while (now_ms() - t0 < 2000) mclBn_pairing(&e, &pp.g, &pp.gt);
        sink = mclBnGT_isOne(&e);
    }

    printf("basic operations (ms)\n");
    {
        params_t pp;
        params_setup(&pp);
        mclBnFr s;
        fr_rand(&s);
        mclBnG1 a, out1;
        mclBnG2 b, out2;
        mclBnGT e, oute;
        mclBnG1_mul(&a, &pp.g, &s);
        mclBnG2_mul(&b, &pp.gt, &s);
        mclBn_pairing(&e, &a, &b);
        mclBnG1 aa[2] = {a, a};
        mclBnG2 bb[2] = {b, b};
        double t;
        int it = iters * 4;
        TIME_MEDIAN(t, it, mclBnG1_mul(&out1, &a, &s));
        printf("  %-22s %.4f\n", "G1 scalar mult", t);
        TIME_MEDIAN(t, it, mclBnG2_mul(&out2, &b, &s));
        printf("  %-22s %.4f\n", "G2 scalar mult", t);
        TIME_MEDIAN(t, it, mclBnGT_pow(&oute, &e, &s));
        printf("  %-22s %.4f\n", "GT exponentiation", t);
        TIME_MEDIAN(t, it, mclBn_pairing(&oute, &a, &b));
        printf("  %-22s %.4f\n", "pairing", t);
        TIME_MEDIAN(t, it, pairing_product(&oute, aa, bb, 2));
        printf("  %-22s %.4f\n", "product of 2 pairings", t);
        TIME_MEDIAN(t, it, hash_to_g1(&out1, "bench", "abc", 3));
        printf("  %-22s %.4f\n", "hash to G1", t);
        sink = mclBnG1_isZero(&out1) + mclBnG2_isZero(&out2) + mclBnGT_isOne(&oute);
    }

    printf("\ntimes (ms)\n");
    printf("%-22s %-9s %8s %8s %8s %8s %8s\n", "scheme", "issuers", "keygen", "rkeygen", "issue", "obtain", "verify");

    /* BBS-NIBS */
    {
        params_t pp;
        params_setup(&pp);
        bbs_issuer_t ik, tmp_ik;
        recipient_t r, tmp_r;
        bbs_keygen(&ik, &pp);
        rkeygen(&r, &pp);
        bbs_presig_t tau, tmp_tau;
        bbs_issue(&tau, &pp, &ik, &r.pk, &r.c, &r.z);
        mclBnG1 M, Mt;
        bbs_sig_t sig, st;
        bbs_obtain(&M, &sig, &pp, &r, &ik.X, &tau, 1);
        double tk, tr, ti, to, tv;
        TIME_MEDIAN(tk, iters, bbs_keygen(&tmp_ik, &pp));
        TIME_MEDIAN(tr, iters, rkeygen(&tmp_r, &pp));
        TIME_MEDIAN(ti, iters, sink += bbs_issue(&tmp_tau, &pp, &ik, &r.pk, &r.c, &r.z));
        TIME_MEDIAN(to, iters, sink += bbs_obtain(&Mt, &st, &pp, &r, &ik.X, &tau, 0));
        TIME_MEDIAN(tv, iters, sink += bbs_verify(&pp, &ik.X, &M, &sig));
        row("BBS-NIBS", "1", tk, tr, ti, to, tv, ISSUER_PK_BYTES, ISSUER_SK_BYTES,
            ISSUER_PK_BYTES, BBS_PRESIG_BYTES - NONCE_LEN, BBS_SIG_BYTES);
    }

    /* PS-NIBS: Construction 1 (Figure 4) of Baldimtsi-Hanzlik-Yadav, ePrint 2026/400 */
    {
        bhy_params_t pp;
        bhy_setup(&pp);
        bhy_ctx_t ctx;
        memset(ctx, 9, sizeof ctx);
        bhy_mpk_t mpk, tmp_mpk;
        bhy_sk_t sk, tmp_sk;
        bhy_keygen_s(&mpk, &sk, &pp);
        bhy_recipient_t r, tmp_r;
        bhy_keygen_r(&r, &pp);
        bhy_presig_t ps, tmp_ps;
        bhy_issue(&ps, &pp, &sk, &r.pub, ctx);
        mclBnG1 m, mt;
        bhy_sig_t sig, st;
        bhy_obtain(&m, &sig, &pp, &r, &mpk, &ps, ctx);
        double tk, tr, ti, to, tv;
        TIME_MEDIAN(tk, iters, bhy_keygen_s(&tmp_mpk, &tmp_sk, &pp));
        TIME_MEDIAN(tr, iters, bhy_keygen_r(&tmp_r, &pp));
        TIME_MEDIAN(ti, iters, sink += bhy_issue(&tmp_ps, &pp, &sk, &r.pub, ctx));
        TIME_MEDIAN(to, iters, sink += bhy_obtain(&mt, &st, &pp, &r, &mpk, &ps, ctx));
        TIME_MEDIAN(tv, iters, sink += bhy_verify(&pp, &mpk, &m, &sig));
        row("PS-NIBS", "1", tk, tr, ti, to, tv, BHY_PK_BYTES, BHY_SK_BYTES, BHY_PK_BYTES, BHY_PRESIG_BYTES,
            BHY_SIG_BYTES);
    }

    /* IH-NIBS */
    {
        params_t pp;
        params_setup(&pp);
        for (size_t a = 0; a < NUM_NS; a++) {
            size_t n = NS[a];
            ih_issuer_t *iks = malloc(n * sizeof *iks);
            mclBnG2 *keys = malloc(n * sizeof *keys);
            for (size_t j = 0; j < n; j++) {
                ih_keygen(&iks[j], &pp);
                keys[j] = iks[j].X;
            }
            ih_set_t set;
            ih_set_init(&set, &pp, keys, n);
            ih_issuer_t tmp_ik;
            recipient_t r, tmp_r;
            rkeygen(&r, &pp);
            size_t i = n / 2;
            ih_presig_t tau, tmp_tau;
            ih_issue(&tau, &pp, &set, i, &iks[i], &r.pk, &r.c, &r.z);
            mclBnG1 M, Mt;
            ih_sig_t sig, st;
            ih_obtain(&M, &sig, &pp, &set, &r, &iks[i].X, &tau, 1);
            double tk, tr, ti, to, tv;
            TIME_MEDIAN(tk, iters, ih_keygen(&tmp_ik, &pp));
            TIME_MEDIAN(tr, iters, rkeygen(&tmp_r, &pp));
            TIME_MEDIAN(ti, iters, sink += ih_issue(&tmp_tau, &pp, &set, i, &iks[i], &r.pk, &r.c, &r.z));
            TIME_MEDIAN(to, iters, { sink += ih_obtain(&Mt, &st, &pp, &set, &r, &iks[i].X, &tau, 0); ih_sig_free(&st); });
            TIME_MEDIAN(tv, iters, sink += ih_verify(&pp, &set, &M, &sig));
            char param[32];
            snprintf(param, sizeof param, "%zu", n);
            row("IH-NIBS", param, tk, tr, ti, to, tv, ISSUER_PK_BYTES, ISSUER_SK_BYTES,
                n * G2_BYTES, IH_PRESIG_BYTES - NONCE_LEN, ih_sig_bytes(&sig));
            ih_sig_free(&sig);
            ih_set_free(&set);
            free(iks);
            free(keys);
        }
    }
    printf("PS-NIBS = Construction 1 (Figure 4) of ePrint 2026/400. keygen = one issuer key pair in every scheme.\n");
    printf("obtain excludes the pre-signature check (eq. 3 / eq. 9 of the IH-NIBS paper; PS-NIBS has none).\n");
    printf("issuers = size of the issuer set; BBS-NIBS and PS-NIBS always have one issuer.\n");

    printf("\nsizes (bytes)\n");
    printf("%-10s %-9s %10s %10s %10s %8s %7s\n", "scheme", "issuers", "issuer pk", "issuer sk", "verif key",
           "presig", "sig");
    for (int k = 0; k < nsizes; k++) {
        size_row_t *s = &sizes[k];
        printf("%-10s %-9s %10zu %10zu %10zu %8zu %7zu\n", s->scheme, s->param, s->ipk, s->isk, s->vk, s->presig,
               s->sig);
    }
    printf("verif key = what the verifier stores (IH-NIBS: all n issuer keys). The message M is 48 bytes in all schemes.\n");
    printf("presig = group elements and scalars sent by the issuer (IH-NIBS includes a 4-byte issuer index).\n");
    return 0;
}
