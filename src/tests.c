#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bbs_nibs.h"
#include "bhy.h"
#include "common.h"
#include "ih_nibs.h"

static int failures = 0;

#define CHECK(cond)                                                         \
    do {                                                                    \
        if (!(cond)) {                                                      \
            printf("    FAILED: %s  (%s:%d)\n", #cond, __FILE__, __LINE__); \
            failures++;                                                     \
        }                                                                   \
    } while (0)

#define RUN(test)                                                          \
    do {                                                                   \
        int before = failures;                                             \
        test();                                                            \
        printf("%-48s %s\n", #test, failures == before ? "ok" : "FAILED"); \
    } while (0)

static params_t PP;
static bhy_params_t BPP;
static const bhy_ctx_t CTX = {7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7,
                              7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7};

/* bit 254 of a uniform scalar is set with prob (p - 2^254)/p = 0.4478.
   mclBnFr_setByCSPRNG gives about 0.406. */
static int bit254(const mclBnFr *x) {
    uint8_t b[32] = {0};
    mclBnFr_getLittleEndian(b, 32, x);
    return (b[31] >> 6) & 1;
}

static void scalar_sampling_is_uniform(void) {
    const int N = 100000;
    int ours = 0, mcl = 0;
    for (int i = 0; i < N; i++) {
        mclBnFr x;
        fr_rand(&x);
        ours += bit254(&x);
        mclBnFr_setByCSPRNG(&x);
        mcl += bit254(&x);
    }
    double p_ours = (double)ours / N, p_mcl = (double)mcl / N;
    CHECK(p_ours > 0.4378 && p_ours < 0.4578);
    CHECK(p_mcl < 0.4378);
}

static void registration_roundtrip(void) {
    recipient_t r;
    rkeygen(&r, &PP);
    CHECK(verify_registration(&PP, &r.pk, &r.c, &r.z));
    mclBnFr one, bad;
    mclBnFr_setInt(&one, 1);
    mclBnFr_add(&bad, &r.z, &one);
    CHECK(!verify_registration(&PP, &r.pk, &r.c, &bad));
}

static void bbs_nibs_correct_and_sound(void) {
    bbs_issuer_t ik, ik2;
    recipient_t r;
    bbs_keygen(&ik, &PP);
    bbs_keygen(&ik2, &PP);
    rkeygen(&r, &PP);
    bbs_presig_t tau, tau2;
    CHECK(bbs_issue(&tau, &PP, &ik, &r.pk, &r.c, &r.z));
    mclBnG1 M, M2, M3;
    bbs_sig_t sig, sig3;
    CHECK(bbs_obtain(&M, &sig, &PP, &r, &ik.X, &tau, 1));
    CHECK(bbs_verify(&PP, &ik.X, &M, &sig));
    CHECK(!bbs_verify(&PP, &ik2.X, &M, &sig));   /* wrong issuer */
    mclBnG1_add(&M2, &M, &PP.g);
    CHECK(!bbs_verify(&PP, &ik.X, &M2, &sig));   /* wrong message */
    CHECK(bbs_issue(&tau2, &PP, &ik, &r.pk, &r.c, &r.z));
    CHECK(bbs_obtain(&M3, &sig3, &PP, &r, &ik.X, &tau2, 1));
    CHECK(!mclBnG1_isEqual(&M, &M3));            /* new message each time */
    CHECK(!bbs_obtain(&M3, &sig3, &PP, &r, &ik2.X, &tau, 1));
}

static void ih_nibs_correct_every_index(void) {
    size_t ns[3] = {1, 2, 5};
    for (int a = 0; a < 3; a++) {
        size_t n = ns[a];
        ih_issuer_t *iks = malloc(n * sizeof *iks);
        mclBnG2 *keys = malloc(n * sizeof *keys);
        for (size_t j = 0; j < n; j++) {
            ih_keygen(&iks[j], &PP);
            keys[j] = iks[j].X;
        }
        ih_set_t set;
        CHECK(ih_set_init(&set, &PP, keys, n));
        recipient_t r;
        rkeygen(&r, &PP);
        for (size_t i = 0; i < n; i++) {
            ih_presig_t tau;
            mclBnG1 M;
            ih_sig_t sig;
            CHECK(ih_issue(&tau, &PP, &set, i, &iks[i], &r.pk, &r.c, &r.z));
            CHECK(ih_obtain(&M, &sig, &PP, &set, &r, &iks[i].X, &tau, 1));
            CHECK(ih_sig_bytes(&sig) == 240 + 64 * n);
            CHECK(ih_verify(&PP, &set, &M, &sig));
            ih_sig_free(&sig);
        }
        ih_set_free(&set);
        free(iks);
        free(keys);
    }
}

static void ih_nibs_rejects_tampering(void) {
    const size_t n = 4;
    ih_issuer_t iks[4];
    mclBnG2 keys[4], other[4];
    for (size_t j = 0; j < n; j++) {
        ih_keygen(&iks[j], &PP);
        keys[j] = iks[j].X;
        ih_issuer_t o;
        ih_keygen(&o, &PP);
        other[j] = o.X;
    }
    ih_set_t set, set2;
    ih_set_init(&set, &PP, keys, n);
    ih_set_init(&set2, &PP, other, n);
    recipient_t r;
    rkeygen(&r, &PP);
    ih_presig_t tau;
    mclBnG1 M, M2;
    ih_sig_t sig, sig_unused;
    CHECK(ih_issue(&tau, &PP, &set, 2, &iks[2], &r.pk, &r.c, &r.z));
    CHECK(ih_obtain(&M, &sig, &PP, &set, &r, &iks[2].X, &tau, 1));
    CHECK(ih_verify(&PP, &set, &M, &sig));
    mclBnG1_add(&M2, &M, &PP.g);
    CHECK(!ih_verify(&PP, &set, &M2, &sig));   /* wrong message */
    CHECK(!ih_verify(&PP, &set2, &M, &sig));   /* set without the real issuer */
    mclBnFr one;
    mclBnFr_setInt(&one, 1);
    mclBnFr_add(&sig.z_eta, &sig.z_eta, &one);
    CHECK(!ih_verify(&PP, &set, &M, &sig));    /* modified response */
    CHECK(!ih_obtain(&M2, &sig_unused, &PP, &set, &r, &iks[1].X, &tau, 1));
    ih_sig_free(&sig);
    ih_set_free(&set);
    ih_set_free(&set2);
}

/* honest signature verifies, and only for its own m and issuer key */
static void bhy_correct_and_sound(void) {
    bhy_mpk_t mpk, mpk2;
    bhy_sk_t sk, sk2;
    bhy_keygen_s(&mpk, &sk, &BPP);
    bhy_keygen_s(&mpk2, &sk2, &BPP);
    bhy_recipient_t r;
    bhy_keygen_r(&r, &BPP);
    bhy_presig_t ps;
    CHECK(bhy_issue(&ps, &BPP, &sk, &r.pub, CTX));
    mclBnG1 m, m2;
    bhy_sig_t sig;
    CHECK(bhy_obtain(&m, &sig, &BPP, &r, &mpk, &ps, CTX));
    CHECK(bhy_verify(&BPP, &mpk, &m, &sig));
    CHECK(!bhy_verify(&BPP, &mpk2, &m, &sig));  /* other issuer */
    mclBnG1_add(&m2, &m, &BPP.g);
    CHECK(!bhy_verify(&BPP, &mpk, &m2, &sig));  /* other message */
    bhy_rpk_t bad = r.pub;
    mclBnFr_add(&bad.s, &bad.s, &bad.c);
    CHECK(!bhy_issue(&ps, &BPP, &sk, &bad, CTX)); /* bad registration proof */
}

/* Sec. 4.2 as printed uses E3^(-c) and g2^(-c): honest signatures fail */
static void bhy_paper_signs_reject_honest_signatures(void) {
    bhy_mpk_t mpk;
    bhy_sk_t sk;
    bhy_keygen_s(&mpk, &sk, &BPP);
    bhy_recipient_t r;
    bhy_keygen_r(&r, &BPP);
    bhy_presig_t ps;
    CHECK(bhy_issue(&ps, &BPP, &sk, &r.pub, CTX));
    mclBnG1 m;
    bhy_sig_t sig;
    CHECK(bhy_obtain(&m, &sig, &BPP, &r, &mpk, &ps, CTX));
    CHECK(bhy_verify(&BPP, &mpk, &m, &sig));
    bhy_verify_opts_t as_printed = {1, 1, 1};
    CHECK(!bhy_verify_with(&BPP, &mpk, &m, &sig, as_printed));
}

/* Sec. 4.2 hash does not include m. From one presignature: pick T2, get c,
   then solve for m. Every run gives a new valid (m, sigma). */
static void bhy_unbound_m_gives_one_more_forgery(void) {
    bhy_mpk_t mpk;
    bhy_sk_t sk;
    bhy_keygen_s(&mpk, &sk, &BPP);
    bhy_recipient_t r;
    bhy_keygen_r(&r, &BPP);
    bhy_presig_t ps;
    CHECK(bhy_issue(&ps, &BPP, &sk, &r.pub, CTX)); /* only one issuance */

    mclBnG1 h, phi2, tmp;
    mclBnFr kappa;
    bhy_hg_hz(&h, &kappa, &r.pub, CTX);
    mclBnG1_mul(&tmp, &ps.B, &r.alpha);
    mclBnG1_add(&phi2, &ps.A, &tmp);

    bhy_verify_opts_t unbound = {0, 1, 0};
    mclBnG1 msgs[5];
    for (int k = 0; k < 5; k++) {
        bhy_sig_t sig;
        mclBnFr u, kp, ap, tau, tmpf;
        fr_rand_nonzero(&u);
        mclBnG1_mul(&sig.psi1, &h, &u);
        mclBnG1_mul(&sig.psi2, &phi2, &u);
        mclBnGT E1, E2, E3, T1, tT;
        bhy_es(&E1, &E2, &E3, &BPP, &mpk, &sig.psi1, &sig.psi2);
        fr_rand(&kp);
        fr_rand(&ap);
        mclBnGT_pow(&T1, &E1, &kp);
        mclBnGT_pow(&tT, &E2, &ap);
        mclBnGT_mul(&T1, &T1, &tT);
        mclBnG1 T2;
        fr_rand(&tau);
        mclBnG1_mul(&T2, &BPP.g2, &tau);
        bhy_hps(&sig.c, &BPP, &mpk, NULL, &sig.psi1, &sig.psi2, &E1, &E2, &E3, &T1, &T2);
        mclBnFr_mul(&tmpf, &sig.c, &kappa);
        mclBnFr_sub(&sig.s_k, &kp, &tmpf);
        mclBnFr_mul(&tmpf, &sig.c, &r.alpha);
        mclBnFr_sub(&sig.s_a, &ap, &tmpf);
        /* m = (T2 g2^-c)^(1/(s_k + s_a)) */
        mclBnFr ssum, inv;
        mclBnFr_add(&ssum, &sig.s_k, &sig.s_a);
        fr_inv(&inv, &ssum);
        mclBnG1 cg2, base;
        mclBnG1_mul(&cg2, &BPP.g2, &sig.c);
        mclBnG1_sub(&base, &T2, &cg2);
        mclBnG1_mul(&msgs[k], &base, &inv);

        CHECK(bhy_verify_with(&BPP, &mpk, &msgs[k], &sig, unbound)); /* accepted as printed */
        CHECK(!bhy_verify(&BPP, &mpk, &msgs[k], &sig));             /* rejected with m hashed */
        for (int j = 0; j < k; j++) CHECK(!mclBnG1_isEqual(&msgs[j], &msgs[k]));
    }
}

/* psi1 = psi2 = 1 makes E1 = E2 = E3 = 1, so any (kappa, alpha) works */
static void bhy_identity_psi_forges_without_issuance(void) {
    bhy_mpk_t mpk;
    bhy_sk_t sk;
    bhy_keygen_s(&mpk, &sk, &BPP);
    mclBnFr kappa, alpha, ka, inv;
    fr_rand(&kappa);
    fr_rand(&alpha);
    mclBnFr_add(&ka, &kappa, &alpha);
    fr_inv(&inv, &ka);
    mclBnG1 m, zero;
    mclBnG1_mul(&m, &BPP.g2, &inv);
    mclBnG1_clear(&zero);
    bhy_sig_t sig;
    bhy_prove(&sig, &BPP, &mpk, &m, &zero, &zero, &kappa, &alpha);
    bhy_verify_opts_t no_identity_check = {1, 0, 0};
    CHECK(bhy_verify_with(&BPP, &mpk, &m, &sig, no_identity_check));
    CHECK(!bhy_verify(&BPP, &mpk, &m, &sig));
}

int main(void) {
    lib_init();
    params_setup(&PP);
    bhy_setup(&BPP);

    RUN(scalar_sampling_is_uniform);
    RUN(registration_roundtrip);
    RUN(bbs_nibs_correct_and_sound);
    RUN(ih_nibs_correct_every_index);
    RUN(ih_nibs_rejects_tampering);
    RUN(bhy_correct_and_sound);
    RUN(bhy_paper_signs_reject_honest_signatures);
    RUN(bhy_unbound_m_gives_one_more_forgery);
    RUN(bhy_identity_psi_forges_without_issuance);

    printf("\n%s (%d failed checks)\n", failures ? "SOME TESTS FAILED" : "ALL TESTS PASSED", failures);
    return failures ? 1 : 0;
}
