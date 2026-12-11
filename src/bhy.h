/* PS-NIBS: Construction 1 (Figure 4) of Baldimtsi-Hanzlik-Yadav, ePrint 2026/400 */
#ifndef BHY_H
#define BHY_H

#include "common.h"

typedef uint8_t bhy_ctx_t[32];

typedef struct {
    mclBnG1 g, g1, g2;
    mclBnG2 gt;
} bhy_params_t;

/* issuer public key (X~, Y~1, Y~2) */
typedef struct {
    mclBnG2 X, Y1, Y2;
} bhy_mpk_t;

/* issuer secret key (x, y1, y2) */
typedef struct {
    mclBnFr x, y1, y2;
} bhy_sk_t;

/* pkR = (g1^(1/alpha), cR, sR) */
typedef struct {
    mclBnG1 pk;
    mclBnFr c, s;
} bhy_rpk_t;

typedef struct {
    mclBnFr alpha;
    bhy_rpk_t pub;
} bhy_recipient_t;

typedef struct {
    mclBnG1 A, B;
} bhy_presig_t;

/* (psi1, psi2, c, s_kappa, s_alpha) */
typedef struct {
    mclBnG1 psi1, psi2;
    mclBnFr c, s_k, s_a;
} bhy_sig_t;

#define BHY_PRESIG_BYTES (2 * G1_BYTES)
#define BHY_SIG_BYTES (2 * G1_BYTES + 3 * FR_BYTES)

void bhy_setup(bhy_params_t *pp);
void bhy_keygen_s(bhy_mpk_t *mpk, bhy_sk_t *sk, const bhy_params_t *pp);
void bhy_keygen_r(bhy_recipient_t *r, const bhy_params_t *pp);
int bhy_verify_r(const bhy_params_t *pp, const mclBnG1 *pk, const mclBnFr *c, const mclBnFr *s);
void bhy_hg_hz(mclBnG1 *h, mclBnFr *kappa, const bhy_rpk_t *pkR, const bhy_ctx_t ctx);
int bhy_issue(bhy_presig_t *out, const bhy_params_t *pp, const bhy_sk_t *sk,
              const bhy_rpk_t *pkR, const bhy_ctx_t ctx);
int bhy_obtain(mclBnG1 *m, bhy_sig_t *sig, const bhy_params_t *pp, const bhy_recipient_t *r,
               const bhy_mpk_t *mpk, const bhy_presig_t *ps, const bhy_ctx_t ctx);

/* Section 4.2 proof */
void bhy_es(mclBnGT *E1, mclBnGT *E2, mclBnGT *E3, const bhy_params_t *pp, const bhy_mpk_t *mpk,
            const mclBnG1 *psi1, const mclBnG1 *psi2);
void bhy_hps(mclBnFr *c, const bhy_params_t *pp, const bhy_mpk_t *mpk, const mclBnG1 *m,
             const mclBnG1 *psi1, const mclBnG1 *psi2, const mclBnGT *E1, const mclBnGT *E2,
             const mclBnGT *E3, const mclBnGT *T1, const mclBnG1 *T2);
void bhy_prove(bhy_sig_t *sig, const bhy_params_t *pp, const bhy_mpk_t *mpk, const mclBnG1 *m,
               const mclBnG1 *psi1, const mclBnG1 *psi2, const mclBnFr *kappa, const mclBnFr *alpha);

/* Verification options. bhy_verify uses BHY_FIXED = {1, 1, 0}; the other settings
   reproduce the version printed in the paper and are only used in tests.c.
   bind_m: m in the challenge hash, check_identity: reject psi1 = 1,
   paper_signs: -c in the verification equations as printed */
typedef struct {
    int bind_m;
    int check_identity;
    int paper_signs;
} bhy_verify_opts_t;

extern const bhy_verify_opts_t BHY_FIXED;

int bhy_verify_with(const bhy_params_t *pp, const bhy_mpk_t *mpk, const mclBnG1 *m, const bhy_sig_t *sig,
                    bhy_verify_opts_t o);
int bhy_verify(const bhy_params_t *pp, const bhy_mpk_t *mpk, const mclBnG1 *m, const bhy_sig_t *sig);

#endif
