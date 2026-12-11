#include "bbs_nibs.h"

/* m = Hm(pp, X~, nu, pkR) */
static void hm(mclBnFr *m, const params_t *pp, const mclBnG2 *X, const uint8_t *nu, const mclBnG1 *pkR) {
    transcript_t t;
    tr_init(&t);
    tr_bytes(&t, pp->digest, 32);
    tr_g2(&t, X);
    tr_bytes(&t, nu, NONCE_LEN);
    tr_g1(&t, pkR);
    hash_to_fr_nonzero(m, "IHNIBS-V01-Hm", &t);
    tr_free(&t);
}

/* c = HF(pp, X~, M, A', A^, T1, T2) */
static void hf(mclBnFr *c, const params_t *pp, const mclBnG2 *X, const mclBnG1 *M, const mclBnG1 *Ap,
               const mclBnG1 *Ah, const mclBnG1 *T1, const mclBnG1 *T2) {
    transcript_t t;
    tr_init(&t);
    tr_bytes(&t, pp->digest, 32);
    tr_g2(&t, X);
    tr_g1(&t, M);
    tr_g1(&t, Ap);
    tr_g1(&t, Ah);
    tr_g1(&t, T1);
    tr_g1(&t, T2);
    hash_to_fr(c, "IHNIBS-V01-HF-BBS", &t);
    tr_free(&t);
}

void bbs_keygen(bbs_issuer_t *isk, const params_t *pp) {
    fr_rand_nonzero(&isk->x);
    mclBnG2_mul(&isk->X, &pp->gt, &isk->x);
}

int bbs_issue(bbs_presig_t *out, const params_t *pp, const bbs_issuer_t *isk,
              const mclBnG1 *pkR, const mclBnFr *cR, const mclBnFr *zR) {
    if (!verify_registration(pp, pkR, cR, zR)) return 0;

    rand_bytes(out->nu, NONCE_LEN);
    mclBnFr m;
    hm(&m, pp, &isk->X, out->nu, pkR);

    /* reject if pkR h^m = 1 or pkR g^m = 1 */
    mclBnG1 P, Q, tmp;
    mclBnG1_mul(&tmp, &pp->h, &m);
    mclBnG1_add(&P, pkR, &tmp);
    if (mclBnG1_isZero(&P)) return 0;
    mclBnG1_mul(&tmp, &pp->g, &m);
    mclBnG1_add(&Q, pkR, &tmp);
    if (mclBnG1_isZero(&Q)) return 0;

    /* xi != -x,  C = (pkR h^m)^(1/(x+xi)) */
    mclBnFr sum, inv;
    do {
        fr_rand(&out->xi);
        mclBnFr_add(&sum, &isk->x, &out->xi);
    } while (mclBnFr_isZero(&sum));
    fr_inv(&inv, &sum);
    mclBnG1_mul(&out->C, &P, &inv);
    return 1;
}

int bbs_obtain(mclBnG1 *M, bbs_sig_t *sig, const params_t *pp, const recipient_t *r,
               const mclBnG2 *X, const bbs_presig_t *tau, int check) {
    if (mclBnG2_isZero(X) || mclBnG1_isZero(&tau->C)) return 0;

    mclBnFr m, mu, one, tmp;
    hm(&m, pp, X, tau->nu, &r->pk);
    mclBnFr_mul(&mu, &r->alpha, &m);

    /* pkR g^m = 1 iff alpha*m = -1 */
    mclBnFr_setInt(&one, 1);
    mclBnFr_add(&tmp, &mu, &one);
    if (mclBnFr_isZero(&tmp)) return 0;

    mclBnG1 P, t1;
    mclBnG1_mul(&t1, &pp->h, &m);
    mclBnG1_add(&P, &r->pk, &t1);
    if (mclBnG1_isZero(&P)) return 0;

    /* eq. (3): e(C, X~ g~^xi) = e(pkR h^m, g~) */
    if (check) {
        mclBnG2 Xg, t2;
        mclBnG2_mul(&t2, &pp->gt, &tau->xi);
        mclBnG2_add(&Xg, X, &t2);
        mclBnG1 a[2] = {tau->C, P};
        mclBnG1_neg(&a[1], &P);
        mclBnG2 b[2] = {Xg, pp->gt};
        if (!pairing_product_is_one(a, b, 2)) return 0;
    }

    /* M = g^(1/(1+mu)) */
    mclBnFr inv;
    fr_inv(&inv, &tmp);
    mclBnG1_mul(M, &pp->g, &inv);

    /* eq. (4): A' = C^(alpha*s), A^ = A'^(-xi) g^s h^eta */
    mclBnFr s, eta, as_;
    fr_rand_nonzero(&s);
    mclBnFr_mul(&eta, &s, &mu);
    mclBnFr_mul(&as_, &r->alpha, &s);
    mclBnG1_mul(&sig->Ap, &tau->C, &as_);
    {
        mclBnG1 base[3] = {sig->Ap, pp->g, pp->h};
        mclBnFr exp[3];
        mclBnFr_neg(&exp[0], &tau->xi);
        exp[1] = s;
        exp[2] = eta;
        g1_multiexp(&sig->Ah, base, exp, 3);
    }

    /* T1 = A'^(-a_xi) g^a_s h^a_eta,  T2 = M^(a_eta+a_s) g^(-a_s) */
    mclBnFr a_xi, a_s, a_eta;
    fr_rand(&a_xi);
    fr_rand(&a_s);
    fr_rand(&a_eta);
    mclBnG1 T1, T2;
    {
        mclBnG1 base[3] = {sig->Ap, pp->g, pp->h};
        mclBnFr exp[3];
        mclBnFr_neg(&exp[0], &a_xi);
        exp[1] = a_s;
        exp[2] = a_eta;
        g1_multiexp(&T1, base, exp, 3);
    }
    {
        mclBnG1 base[2] = {*M, pp->g};
        mclBnFr exp[2];
        mclBnFr_add(&exp[0], &a_eta, &a_s);
        mclBnFr_neg(&exp[1], &a_s);
        g1_multiexp(&T2, base, exp, 2);
    }

    hf(&sig->c, pp, X, M, &sig->Ap, &sig->Ah, &T1, &T2);
    mclBnFr_mul(&tmp, &sig->c, &tau->xi);
    mclBnFr_sub(&sig->z_xi, &a_xi, &tmp);
    mclBnFr_mul(&tmp, &sig->c, &s);
    mclBnFr_sub(&sig->z_s, &a_s, &tmp);
    mclBnFr_mul(&tmp, &sig->c, &eta);
    mclBnFr_sub(&sig->z_eta, &a_eta, &tmp);
    return 1;
}

int bbs_verify(const params_t *pp, const mclBnG2 *X, const mclBnG1 *M, const bbs_sig_t *sig) {
    if (mclBnG2_isZero(X) || mclBnG1_isZero(M) || mclBnG1_isEqual(M, &pp->g) ||
        mclBnG1_isZero(&sig->Ap) || mclBnG1_isZero(&sig->Ah))
        return 0;

    /* eq. (6): e(A', X~) = e(A^, g~) */
    {
        mclBnG1 a[2];
        a[0] = sig->Ap;
        mclBnG1_neg(&a[1], &sig->Ah);
        mclBnG2 b[2] = {*X, pp->gt};
        if (!pairing_product_is_one(a, b, 2)) return 0;
    }

    /* eq. (7) */
    mclBnG1 T1, T2;
    {
        mclBnG1 base[4] = {sig->Ap, pp->g, pp->h, sig->Ah};
        mclBnFr exp[4];
        mclBnFr_neg(&exp[0], &sig->z_xi);
        exp[1] = sig->z_s;
        exp[2] = sig->z_eta;
        exp[3] = sig->c;
        g1_multiexp(&T1, base, exp, 4);
    }
    {
        mclBnG1 base[2] = {*M, pp->g};
        mclBnFr exp[2];
        mclBnFr_add(&exp[0], &sig->z_eta, &sig->z_s);
        mclBnFr_neg(&exp[1], &sig->z_s);
        g1_multiexp(&T2, base, exp, 2);
    }
    mclBnFr c2;
    hf(&c2, pp, X, M, &sig->Ap, &sig->Ah, &T1, &T2);
    return mclBnFr_isEqual(&c2, &sig->c);
}
