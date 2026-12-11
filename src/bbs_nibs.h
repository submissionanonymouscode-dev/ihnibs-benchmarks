/* BBS-NIBS (Section 3.1), single issuer */
#ifndef BBS_NIBS_H
#define BBS_NIBS_H

#include "common.h"

typedef struct {
    mclBnFr x;
    mclBnG2 X; /* g~^x */
} bbs_issuer_t;

/* tau = ((xi, C), nu) */
typedef struct {
    mclBnFr xi;
    mclBnG1 C;
    uint8_t nu[NONCE_LEN];
} bbs_presig_t;

/* (A', A^, c, z_xi, z_s, z_eta) */
typedef struct {
    mclBnG1 Ap, Ah;
    mclBnFr c, z_xi, z_s, z_eta;
} bbs_sig_t;

#define BBS_PRESIG_BYTES (FR_BYTES + G1_BYTES + NONCE_LEN)
#define BBS_SIG_BYTES (2 * G1_BYTES + 4 * FR_BYTES)

void bbs_keygen(bbs_issuer_t *isk, const params_t *pp);
int bbs_issue(bbs_presig_t *out, const params_t *pp, const bbs_issuer_t *isk,
              const mclBnG1 *pkR, const mclBnFr *cR, const mclBnFr *zR);
/* check = 1: verify the pre-signature (eq. 3) first */
int bbs_obtain(mclBnG1 *M, bbs_sig_t *sig, const params_t *pp, const recipient_t *r,
               const mclBnG2 *X, const bbs_presig_t *tau, int check);
int bbs_verify(const params_t *pp, const mclBnG2 *X, const mclBnG1 *M, const bbs_sig_t *sig);

#endif
