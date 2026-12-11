/* IH-NIBS (Section 5). Issuer indices are 0-based here. */
#ifndef IH_NIBS_H
#define IH_NIBS_H

#include "common.h"

/* issuer set I = (X~_1, ..., X~_n) */
typedef struct {
    size_t n;
    mclBnG2 *keys;
    uint8_t sid[32]; /* hash of (pp, I) */
} ih_set_t;

typedef struct {
    mclBnFr x;
    mclBnG2 X;
} ih_issuer_t;

/* tau = ((i, xi, C), nu) */
typedef struct {
    size_t i;
    mclBnFr xi;
    mclBnG1 C;
    uint8_t nu[NONCE_LEN];
} ih_presig_t;

/* (X~', sigma', z_s, z_eta, z_xi, (c_j, z_theta_j) for j = 1..n) */
typedef struct {
    mclBnG2 Xp;
    mclBnG1 sp;
    mclBnFr z_s, z_eta, z_xi;
    size_t n;
    mclBnFr *c;
    mclBnFr *z_theta;
} ih_sig_t;

#define IH_PRESIG_BYTES (FR_BYTES + G1_BYTES + NONCE_LEN + 4)
size_t ih_sig_bytes(const ih_sig_t *s);

int ih_set_init(ih_set_t *set, const params_t *pp, const mclBnG2 *keys, size_t n);
void ih_set_free(ih_set_t *set);
void ih_sig_free(ih_sig_t *s);

void ih_keygen(ih_issuer_t *isk, const params_t *pp);
int ih_issue(ih_presig_t *out, const params_t *pp, const ih_set_t *set, size_t i, const ih_issuer_t *isk,
             const mclBnG1 *pkR, const mclBnFr *cR, const mclBnFr *zR);
int ih_obtain(mclBnG1 *M, ih_sig_t *sig, const params_t *pp, const ih_set_t *set, const recipient_t *r,
              const mclBnG2 *pk_i, const ih_presig_t *tau, int check);
int ih_verify(const params_t *pp, const ih_set_t *set, const mclBnG1 *M, const ih_sig_t *sig);

#endif
