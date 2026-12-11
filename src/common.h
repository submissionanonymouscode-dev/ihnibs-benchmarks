#ifndef COMMON_H
#define COMMON_H

#include <mcl/bn_c384_256.h>
#include <stddef.h>
#include <stdint.h>

#define NONCE_LEN 32
#define G1_BYTES 48
#define G2_BYTES 96
#define FR_BYTES 32

void lib_init(void);

/* byte buffer for hash inputs, every item is length-prefixed */
typedef struct {
    uint8_t *buf;
    size_t len, cap;
} transcript_t;

void tr_init(transcript_t *t);
void tr_free(transcript_t *t);
void tr_bytes(transcript_t *t, const void *data, size_t n);
void tr_u64(transcript_t *t, uint64_t v);
void tr_fr(transcript_t *t, const mclBnFr *x);
void tr_g1(transcript_t *t, const mclBnG1 *x);
void tr_g2(transcript_t *t, const mclBnG2 *x);
void tr_gt(transcript_t *t, const mclBnGT *x);

/* hash to Z_p: SHA-512(dst || input) mod p */
void hash_to_fr(mclBnFr *out, const char *dst, const transcript_t *t);
void hash_to_fr_nonzero(mclBnFr *out, const char *dst, const transcript_t *t);
/* hash to G1 / G2 (RFC 9380) */
void hash_to_g1(mclBnG1 *out, const char *dst, const void *msg, size_t n);
void hash_to_g2(mclBnG2 *out, const char *dst, const void *msg, size_t n);

void fr_rand(mclBnFr *x);
void fr_rand_nonzero(mclBnFr *x);
void rand_bytes(uint8_t *buf, size_t n);

/* prod_i e(a[i], b[i]) */
void pairing_product(mclBnGT *out, const mclBnG1 *a, const mclBnG2 *b, size_t n);
int pairing_product_is_one(const mclBnG1 *a, const mclBnG2 *b, size_t n);
/* prod_i base[i]^exp[i] */
void g1_multiexp(mclBnG1 *out, const mclBnG1 *base, const mclBnFr *exp, size_t n);
void g2_multiexp(mclBnG2 *out, const mclBnG2 *base, const mclBnFr *exp, size_t n);
void fr_inv(mclBnFr *out, const mclBnFr *x);

/* public parameters for BBS-NIBS and IH-NIBS */
typedef struct {
    mclBnG1 g, h;
    mclBnG2 gt;         /* g~ */
    uint8_t digest[32]; /* hash of (g, h, g~), used for pp in hash inputs */
} params_t;

void params_setup(params_t *pp);

/* recipient key: alpha, pkR = g^(1/alpha), proof piR = (c, z) */
typedef struct {
    mclBnFr alpha;
    mclBnG1 pk;
    mclBnFr c, z;
} recipient_t;

void rkeygen(recipient_t *r, const params_t *pp);
int verify_registration(const params_t *pp, const mclBnG1 *pk, const mclBnFr *c, const mclBnFr *z);

#endif
