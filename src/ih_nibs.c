#include "ih_nibs.h"

#include <stdlib.h>
#include <string.h>

#include "sha2.h"

size_t ih_sig_bytes(const ih_sig_t *s) {
    return G1_BYTES + G2_BYTES + FR_BYTES * (3 + 2 * s->n);
}

int ih_set_init(ih_set_t *set, const params_t *pp, const mclBnG2 *keys, size_t n) {
    if (n == 0) return 0;
    for (size_t a = 0; a < n; a++) {
        if (mclBnG2_isZero(&keys[a])) return 0;
        for (size_t b = a + 1; b < n; b++)
            if (mclBnG2_isEqual(&keys[a], &keys[b])) return 0;
    }
    set->n = n;
    set->keys = malloc(n * sizeof(mclBnG2));
    memcpy(set->keys, keys, n * sizeof(mclBnG2));

    transcript_t t;
    tr_init(&t);
    tr_bytes(&t, pp->digest, 32);
    tr_u64(&t, n);
    for (size_t j = 0; j < n; j++) tr_g2(&t, &keys[j]);
    sha256(set->sid, t.buf, t.len);
    tr_free(&t);
    return 1;
}

void ih_set_free(ih_set_t *set) {
    free(set->keys);
    set->keys = NULL;
}

void ih_sig_free(ih_sig_t *s) {
    free(s->c);
    free(s->z_theta);
    s->c = s->z_theta = NULL;
}

/* m = Hm(sid, i, nu, pkR) */
static void hm(mclBnFr *m, const ih_set_t *set, size_t i, const uint8_t *nu, const mclBnG1 *pkR) {
    transcript_t t;
    tr_init(&t);
    tr_bytes(&t, set->sid, 32);
    tr_u64(&t, i);
    tr_bytes(&t, nu, NONCE_LEN);
    tr_g1(&t, pkR);
    hash_to_fr_nonzero(m, "IHNIBS-V01-Hm-IH", &t);
    tr_free(&t);
}

/* c = HF(sid, M, X~', sigma', T1, T2, U_1..U_n) */
static void hf(mclBnFr *c, const ih_set_t *set, const mclBnG1 *M, const mclBnG2 *Xp, const mclBnG1 *sp,
               const mclBnGT *T1, const mclBnG1 *T2, const mclBnG2 *U) {
    transcript_t t;
    tr_init(&t);
    tr_bytes(&t, set->sid, 32);
    tr_g1(&t, M);
    tr_g2(&t, Xp);
    tr_g1(&t, sp);
    tr_gt(&t, T1);
    tr_g1(&t, T2);
    for (size_t j = 0; j < set->n; j++) tr_g2(&t, &U[j]);
    hash_to_fr(c, "IHNIBS-V01-HF-IH", &t);
    tr_free(&t);
}

void ih_keygen(ih_issuer_t *isk, const params_t *pp) {
    fr_rand_nonzero(&isk->x);
    mclBnG2_mul(&isk->X, &pp->gt, &isk->x);
}

/* i is stored with the issuer key instead of searching for X~_i = g~^x_i */
int ih_issue(ih_presig_t *out, const params_t *pp, const ih_set_t *set, size_t i, const ih_issuer_t *isk,
             const mclBnG1 *pkR, const mclBnFr *cR, const mclBnFr *zR) {
    if (i >= set->n || !mclBnG2_isEqual(&set->keys[i], &isk->X) || mclBnFr_isZero(&isk->x)) return 0;
    if (!verify_registration(pp, pkR, cR, zR)) return 0; /* eq. (8) */

    out->i = i;
    rand_bytes(out->nu, NONCE_LEN);
    mclBnFr m;
    hm(&m, set, i, out->nu, pkR);

    mclBnG1 P, Q, tmp;
    mclBnG1_mul(&tmp, &pp->h, &m);
    mclBnG1_add(&P, pkR, &tmp);
    if (mclBnG1_isZero(&P)) return 0;
    mclBnG1_mul(&tmp, &pp->g, &m);
    mclBnG1_add(&Q, pkR, &tmp);
    if (mclBnG1_isZero(&Q)) return 0;

    /* C = (pkR h^m)^(1/(x_i + xi)) */
    mclBnFr sum, inv;
    do {
        fr_rand(&out->xi);
        mclBnFr_add(&sum, &isk->x, &out->xi);
    } while (mclBnFr_isZero(&sum));
    fr_inv(&inv, &sum);
    mclBnG1_mul(&out->C, &P, &inv);
    return 1;
}

int ih_obtain(mclBnG1 *M, ih_sig_t *sig, const params_t *pp, const ih_set_t *set, const recipient_t *r,
              const mclBnG2 *pk_i, const ih_presig_t *tau, int check) {
    const size_t n = set->n, i = tau->i;
    if (i >= n || !mclBnG2_isEqual(&set->keys[i], pk_i) || mclBnG1_isZero(&tau->C)) return 0;

    mclBnFr m, mu, one, onemu;
    hm(&m, set, i, tau->nu, &r->pk);
    mclBnFr_mul(&mu, &r->alpha, &m);
    mclBnFr_setInt(&one, 1);
    mclBnFr_add(&onemu, &one, &mu);
    if (mclBnFr_isZero(&onemu)) return 0; /* alpha*m = -1 */

    mclBnG1 P, t1;
    mclBnG1_mul(&t1, &pp->h, &m);
    mclBnG1_add(&P, &r->pk, &t1);
    if (mclBnG1_isZero(&P)) return 0;

    /* eq. (9): e(C, X~_i g~^xi) = e(g^(1/alpha) h^m, g~) */
    if (check) {
        mclBnG2 Xg, t2;
        mclBnG2_mul(&t2, &pp->gt, &tau->xi);
        mclBnG2_add(&Xg, pk_i, &t2);
        mclBnG1 a[2];
        a[0] = tau->C;
        mclBnG1_neg(&a[1], &P);
        mclBnG2 b[2] = {Xg, pp->gt};
        if (!pairing_product_is_one(a, b, 2)) return 0;
    }

    /* M = g^(1/(1+mu)), X~' = X~_i g~^theta, sigma' = C^(alpha*s), eta = s*mu, xi' = xi - theta */
    mclBnFr inv, s, theta, eta, xip, as_;
    fr_inv(&inv, &onemu);
    mclBnG1_mul(M, &pp->g, &inv);
    fr_rand_nonzero(&s);
    fr_rand(&theta);
    {
        mclBnG2 t2;
        mclBnG2_mul(&t2, &pp->gt, &theta);
        mclBnG2_add(&sig->Xp, pk_i, &t2);
    }
    mclBnFr_mul(&as_, &r->alpha, &s);
    mclBnG1_mul(&sig->sp, &tau->C, &as_);
    mclBnFr_mul(&eta, &s, &mu);
    mclBnFr_sub(&xip, &tau->xi, &theta);

    mclBnFr a_s, a_eta, a_xi, a_theta;
    fr_rand(&a_s);
    fr_rand(&a_eta);
    fr_rand(&a_xi);
    fr_rand(&a_theta);

    /* T1 = e(g^a_s h^a_eta sigma'^(-a_xi), g~) */
    mclBnGT T1;
    {
        mclBnG1 base[3] = {pp->g, pp->h, sig->sp}, A;
        mclBnFr exp[3];
        exp[0] = a_s;
        exp[1] = a_eta;
        mclBnFr_neg(&exp[2], &a_xi);
        g1_multiexp(&A, base, exp, 3);
        mclBn_pairing(&T1, &A, &pp->gt);
    }
    /* T2 = M^(a_eta+a_s) g^(-a_s) */
    mclBnG1 T2;
    {
        mclBnG1 base[2] = {*M, pp->g};
        mclBnFr exp[2];
        mclBnFr_add(&exp[0], &a_eta, &a_s);
        mclBnFr_neg(&exp[1], &a_s);
        g1_multiexp(&T2, base, exp, 2);
    }

    /* OR proof: U_i = g~^a_theta, simulated U_j = g~^z_j (X~' / X~_j)^c_j */
    sig->n = n;
    sig->c = calloc(n, sizeof(mclBnFr));
    sig->z_theta = calloc(n, sizeof(mclBnFr));
    mclBnG2 *U = malloc(n * sizeof(mclBnG2));
    mclBnFr c_others;
    mclBnFr_clear(&c_others);
    for (size_t j = 0; j < n; j++) {
        if (j == i) {
            mclBnG2_mul(&U[j], &pp->gt, &a_theta);
        } else {
            fr_rand(&sig->c[j]);
            fr_rand(&sig->z_theta[j]);
            mclBnG2 base[2] = {pp->gt, sig->Xp};
            mclBnG2_sub(&base[1], &sig->Xp, &set->keys[j]);
            mclBnFr exp[2] = {sig->z_theta[j], sig->c[j]};
            g2_multiexp(&U[j], base, exp, 2);
            mclBnFr_add(&c_others, &c_others, &sig->c[j]);
        }
    }

    mclBnFr c, tmp;
    hf(&c, set, M, &sig->Xp, &sig->sp, &T1, &T2, U);
    free(U);
    mclBnFr_sub(&sig->c[i], &c, &c_others);
    mclBnFr_mul(&tmp, &sig->c[i], &theta);
    mclBnFr_sub(&sig->z_theta[i], &a_theta, &tmp);
    mclBnFr_mul(&tmp, &c, &s);
    mclBnFr_sub(&sig->z_s, &a_s, &tmp);
    mclBnFr_mul(&tmp, &c, &eta);
    mclBnFr_sub(&sig->z_eta, &a_eta, &tmp);
    mclBnFr_mul(&tmp, &c, &xip);
    mclBnFr_sub(&sig->z_xi, &a_xi, &tmp);
    return 1;
}

int ih_verify(const params_t *pp, const ih_set_t *set, const mclBnG1 *M, const ih_sig_t *sig) {
    const size_t n = set->n;
    if (sig->n != n || mclBnG1_isZero(M) || mclBnG1_isEqual(M, &pp->g) || mclBnG1_isZero(&sig->sp)) return 0;

    mclBnFr c;
    mclBnFr_clear(&c);
    for (size_t j = 0; j < n; j++) mclBnFr_add(&c, &c, &sig->c[j]);

    /* eq. (11), rewritten as e(g^z_s h^z_eta sigma'^(-z_xi), g~) e(sigma'^c, X~')
       so the exponentiations are in G1 */
    mclBnGT T1;
    {
        mclBnG1 base[3] = {pp->g, pp->h, sig->sp}, a[2];
        mclBnFr exp[3];
        exp[0] = sig->z_s;
        exp[1] = sig->z_eta;
        mclBnFr_neg(&exp[2], &sig->z_xi);
        g1_multiexp(&a[0], base, exp, 3);
        mclBnG1_mul(&a[1], &sig->sp, &c);
        mclBnG2 b[2] = {pp->gt, sig->Xp};
        pairing_product(&T1, a, b, 2);
    }
    mclBnG1 T2;
    {
        mclBnG1 base[2] = {*M, pp->g};
        mclBnFr exp[2];
        mclBnFr_add(&exp[0], &sig->z_eta, &sig->z_s);
        mclBnFr_neg(&exp[1], &sig->z_s);
        g1_multiexp(&T2, base, exp, 2);
    }
    mclBnG2 *U = malloc(n * sizeof(mclBnG2));
    for (size_t j = 0; j < n; j++) {
        mclBnG2 base[2] = {pp->gt, sig->Xp};
        mclBnG2_sub(&base[1], &sig->Xp, &set->keys[j]);
        mclBnFr exp[2] = {sig->z_theta[j], sig->c[j]};
        g2_multiexp(&U[j], base, exp, 2);
    }
    mclBnFr c2;
    hf(&c2, set, M, &sig->Xp, &sig->sp, &T1, &T2, U);
    free(U);
    return mclBnFr_isEqual(&c, &c2);
}
