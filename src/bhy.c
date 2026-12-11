#include "bhy.h"

#include <string.h>

const bhy_verify_opts_t BHY_FIXED = {1, 1, 0};

#define DST_GEN "BHY26-V01-BLS12381-generators"
#define DST_HG "BHY26-V01-BLS12381-HG"
#define DST_HZ "BHY26-V01-HZ"
#define DST_HR "BHY26-V01-HR"
#define DST_HPS "BHY26-V01-HPS"

void bhy_setup(bhy_params_t *pp) {
    hash_to_g1(&pp->g, DST_GEN, "g", 1);
    hash_to_g1(&pp->g1, DST_GEN, "g1", 2);
    hash_to_g1(&pp->g2, DST_GEN, "g2", 2);
    hash_to_g2(&pp->gt, DST_GEN, "g~", 2);
}

/* KeyGenS: sk = (x, y1, y2), pk = (g~^x, g~^y1, g~^y2) */
void bhy_keygen_s(bhy_mpk_t *mpk, bhy_sk_t *sk, const bhy_params_t *pp) {
    fr_rand_nonzero(&sk->x);
    fr_rand_nonzero(&sk->y1);
    fr_rand_nonzero(&sk->y2);
    mclBnG2_mul(&mpk->X, &pp->gt, &sk->x);
    mclBnG2_mul(&mpk->Y1, &pp->gt, &sk->y1);
    mclBnG2_mul(&mpk->Y2, &pp->gt, &sk->y2);
}

static void hr(mclBnFr *c, const bhy_params_t *pp, const mclBnG1 *pk, const mclBnG1 *T) {
    transcript_t t;
    tr_init(&t);
    tr_g1(&t, &pp->g1);
    tr_g1(&t, pk);
    tr_g1(&t, T);
    hash_to_fr(c, DST_HR, &t);
    tr_free(&t);
}

/* KeyGenR: pk' = g1^(1/alpha), T = pk'^alpha', cR = H(g1, pk', T), sR = alpha' - cR*alpha */
void bhy_keygen_r(bhy_recipient_t *r, const bhy_params_t *pp) {
    mclBnFr inv, a, tmp;
    mclBnG1 T;
    fr_rand_nonzero(&r->alpha);
    fr_inv(&inv, &r->alpha);
    mclBnG1_mul(&r->pub.pk, &pp->g1, &inv);
    fr_rand_nonzero(&a);
    mclBnG1_mul(&T, &r->pub.pk, &a);
    hr(&r->pub.c, pp, &r->pub.pk, &T);
    mclBnFr_mul(&tmp, &r->pub.c, &r->alpha);
    mclBnFr_sub(&r->pub.s, &a, &tmp);
}

int bhy_verify_r(const bhy_params_t *pp, const mclBnG1 *pk, const mclBnFr *c, const mclBnFr *s) {
    if (mclBnG1_isZero(pk)) return 0;
    mclBnG1 base[2] = {pp->g1, *pk}, T;
    mclBnFr exp[2] = {*c, *s};
    g1_multiexp(&T, base, exp, 2);
    mclBnFr c2;
    hr(&c2, pp, pk, &T);
    return mclBnFr_isEqual(c, &c2);
}

/* h = HG(pkR, c), kappa = HZ(pkR, c) */
void bhy_hg_hz(mclBnG1 *h, mclBnFr *kappa, const bhy_rpk_t *pkR, const bhy_ctx_t ctx) {
    transcript_t t;
    tr_init(&t);
    tr_g1(&t, &pkR->pk);
    tr_fr(&t, &pkR->c);
    tr_fr(&t, &pkR->s);
    tr_bytes(&t, ctx, 32);
    hash_to_g1(h, DST_HG, t.buf, t.len);
    hash_to_fr_nonzero(kappa, DST_HZ, &t);
    tr_free(&t);
}

/* Issue (Fig. 4): A = h^(x + y1 kappa) g1^r,  B = pk'^(-r) h^y2 */
int bhy_issue(bhy_presig_t *out, const bhy_params_t *pp, const bhy_sk_t *sk,
              const bhy_rpk_t *pkR, const bhy_ctx_t ctx) {
    if (!bhy_verify_r(pp, &pkR->pk, &pkR->c, &pkR->s)) return 0;
    mclBnG1 h;
    mclBnFr kappa, r, e;
    bhy_hg_hz(&h, &kappa, pkR, ctx);
    fr_rand_nonzero(&r);

    mclBnFr_mul(&e, &sk->y1, &kappa);
    mclBnFr_add(&e, &e, &sk->x);
    {
        mclBnG1 base[2] = {h, pp->g1};
        mclBnFr exp[2] = {e, r};
        g1_multiexp(&out->A, base, exp, 2);
    }
    {
        mclBnG1 base[2] = {pkR->pk, h};
        mclBnFr exp[2];
        mclBnFr_neg(&exp[0], &r);
        exp[1] = sk->y2;
        g1_multiexp(&out->B, base, exp, 2);
    }
    return 1;
}

/* E1 = e(psi1, Y~1), E2 = e(psi1, Y~2), E3 = e(psi1, X~^-1) e(psi2, g~) */
void bhy_es(mclBnGT *E1, mclBnGT *E2, mclBnGT *E3, const bhy_params_t *pp, const bhy_mpk_t *mpk,
            const mclBnG1 *psi1, const mclBnG1 *psi2) {
    mclBn_pairing(E1, psi1, &mpk->Y1);
    mclBn_pairing(E2, psi1, &mpk->Y2);
    mclBnG1 a[2];
    mclBnG1_neg(&a[0], psi1);
    a[1] = *psi2;
    mclBnG2 b[2] = {mpk->X, pp->gt};
    pairing_product(E3, a, b, 2);
}

/* H(g, g2, g~, X~, Y~1, Y~2, [m], psi1, psi2, E1, E2, E3, T1, T2), m = NULL leaves m out */
void bhy_hps(mclBnFr *c, const bhy_params_t *pp, const bhy_mpk_t *mpk, const mclBnG1 *m,
             const mclBnG1 *psi1, const mclBnG1 *psi2, const mclBnGT *E1, const mclBnGT *E2,
             const mclBnGT *E3, const mclBnGT *T1, const mclBnG1 *T2) {
    transcript_t t;
    tr_init(&t);
    tr_g1(&t, &pp->g);
    tr_g1(&t, &pp->g2);
    tr_g2(&t, &pp->gt);
    tr_g2(&t, &mpk->X);
    tr_g2(&t, &mpk->Y1);
    tr_g2(&t, &mpk->Y2);
    if (m) tr_g1(&t, m);
    tr_g1(&t, psi1);
    tr_g1(&t, psi2);
    tr_gt(&t, E1);
    tr_gt(&t, E2);
    tr_gt(&t, E3);
    tr_gt(&t, T1);
    tr_g1(&t, T2);
    hash_to_fr(c, DST_HPS, &t);
    tr_free(&t);
}

/* T1 = E1^k' E2^a', T2 = m^(k'+a'), s_k = k' - c*kappa, s_a = a' - c*alpha */
void bhy_prove(bhy_sig_t *sig, const bhy_params_t *pp, const bhy_mpk_t *mpk, const mclBnG1 *m,
               const mclBnG1 *psi1, const mclBnG1 *psi2, const mclBnFr *kappa, const mclBnFr *alpha) {
    mclBnGT E1, E2, E3, T1, tmpT;
    bhy_es(&E1, &E2, &E3, pp, mpk, psi1, psi2);
    mclBnFr kp, ap, sum, tmp;
    fr_rand_nonzero(&kp);
    fr_rand_nonzero(&ap);
    mclBnGT_pow(&T1, &E1, &kp);
    mclBnGT_pow(&tmpT, &E2, &ap);
    mclBnGT_mul(&T1, &T1, &tmpT);
    mclBnG1 T2;
    mclBnFr_add(&sum, &kp, &ap);
    mclBnG1_mul(&T2, m, &sum);
    sig->psi1 = *psi1;
    sig->psi2 = *psi2;
    bhy_hps(&sig->c, pp, mpk, m, psi1, psi2, &E1, &E2, &E3, &T1, &T2);
    mclBnFr_mul(&tmp, &sig->c, kappa);
    mclBnFr_sub(&sig->s_k, &kp, &tmp);
    mclBnFr_mul(&tmp, &sig->c, alpha);
    mclBnFr_sub(&sig->s_a, &ap, &tmp);
}

/* T1 = E1^s_k E2^s_a E3^c,  T2 = m^(s_k+s_a) g2^c  (the paper has -c, which is wrong for s = a - c*w) */
int bhy_verify_with(const bhy_params_t *pp, const bhy_mpk_t *mpk, const mclBnG1 *m, const bhy_sig_t *sig,
                    bhy_verify_opts_t o) {
    if (o.check_identity && (mclBnG1_isZero(&sig->psi1) || mclBnG1_isZero(m))) return 0;
    mclBnGT E1, E2, E3, T1, tmpT;
    bhy_es(&E1, &E2, &E3, pp, mpk, &sig->psi1, &sig->psi2);
    mclBnFr cc;
    if (o.paper_signs) mclBnFr_neg(&cc, &sig->c);
    else cc = sig->c;
    mclBnGT_pow(&T1, &E1, &sig->s_k);
    mclBnGT_pow(&tmpT, &E2, &sig->s_a);
    mclBnGT_mul(&T1, &T1, &tmpT);
    mclBnGT_pow(&tmpT, &E3, &cc);
    mclBnGT_mul(&T1, &T1, &tmpT);
    mclBnG1 T2;
    {
        mclBnG1 base[2] = {*m, pp->g2};
        mclBnFr exp[2];
        mclBnFr_add(&exp[0], &sig->s_k, &sig->s_a);
        exp[1] = cc;
        g1_multiexp(&T2, base, exp, 2);
    }
    mclBnFr c2;
    bhy_hps(&c2, pp, mpk, o.bind_m ? m : NULL, &sig->psi1, &sig->psi2, &E1, &E2, &E3, &T1, &T2);
    return mclBnFr_isEqual(&c2, &sig->c);
}

int bhy_verify(const bhy_params_t *pp, const bhy_mpk_t *mpk, const mclBnG1 *m, const bhy_sig_t *sig) {
    return bhy_verify_with(pp, mpk, m, sig, BHY_FIXED);
}

/* Obtain (Fig. 4) */
int bhy_obtain(mclBnG1 *m, bhy_sig_t *sig, const bhy_params_t *pp, const bhy_recipient_t *r,
               const bhy_mpk_t *mpk, const bhy_presig_t *ps, const bhy_ctx_t ctx) {
    mclBnG1 h;
    mclBnFr kappa, ka;
    bhy_hg_hz(&h, &kappa, &r->pub, ctx);
    mclBnFr_add(&ka, &kappa, &r->alpha);
    if (mclBnFr_isZero(&ka)) return 0;

    /* phi2 = A B^alpha = h^(x + y1 kappa + y2 alpha) */
    mclBnG1 phi2, tmp;
    mclBnG1_mul(&tmp, &ps->B, &r->alpha);
    mclBnG1_add(&phi2, &ps->A, &tmp);

    /* m = g2^(1/(kappa+alpha)), psi = (h^u, phi2^u) */
    mclBnFr inv, u;
    fr_inv(&inv, &ka);
    mclBnG1_mul(m, &pp->g2, &inv);
    fr_rand_nonzero(&u);
    mclBnG1 psi1, psi2;
    mclBnG1_mul(&psi1, &h, &u);
    mclBnG1_mul(&psi2, &phi2, &u);

    bhy_prove(sig, pp, mpk, m, &psi1, &psi2, &kappa, &r->alpha);
    return 1;
}
