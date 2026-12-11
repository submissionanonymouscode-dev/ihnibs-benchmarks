#include "common.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#if defined(__APPLE__)
#include <sys/types.h>
#include <sys/random.h>
#endif

#include "sha2.h"

void lib_init(void) {
    if (mclBn_init(MCL_BLS12_381, MCLBN_COMPILED_TIME_VAR) != 0) {
        fprintf(stderr, "mclBn_init failed\n");
        exit(1);
    }
    mclBn_setETHserialization(1);
    mclBn_setMapToMode(MCL_MAP_TO_MODE_HASH_TO_CURVE);
}

/* transcript */

void tr_init(transcript_t *t) {
    t->cap = 1024;
    t->len = 0;
    t->buf = malloc(t->cap);
}

void tr_free(transcript_t *t) {
    free(t->buf);
    t->buf = NULL;
    t->len = t->cap = 0;
}

static void tr_raw(transcript_t *t, const void *data, size_t n) {
    if (t->len + n > t->cap) {
        while (t->len + n > t->cap) t->cap *= 2;
        t->buf = realloc(t->buf, t->cap);
    }
    memcpy(t->buf + t->len, data, n);
    t->len += n;
}

void tr_bytes(transcript_t *t, const void *data, size_t n) {
    uint8_t len[8];
    for (int i = 0; i < 8; i++) len[i] = (uint8_t)((uint64_t)n >> (8 * i));
    tr_raw(t, len, 8);
    tr_raw(t, data, n);
}

void tr_u64(transcript_t *t, uint64_t v) {
    uint8_t b[8];
    for (int i = 0; i < 8; i++) b[i] = (uint8_t)(v >> (8 * i));
    tr_bytes(t, b, 8);
}

void tr_fr(transcript_t *t, const mclBnFr *x) {
    uint8_t b[64];
    size_t n = mclBnFr_serialize(b, sizeof b, x);
    tr_bytes(t, b, n);
}

void tr_g1(transcript_t *t, const mclBnG1 *x) {
    uint8_t b[128];
    size_t n = mclBnG1_serialize(b, sizeof b, x);
    tr_bytes(t, b, n);
}

void tr_g2(transcript_t *t, const mclBnG2 *x) {
    uint8_t b[256];
    size_t n = mclBnG2_serialize(b, sizeof b, x);
    tr_bytes(t, b, n);
}

void tr_gt(transcript_t *t, const mclBnGT *x) {
    uint8_t b[1024];
    size_t n = mclBnGT_serialize(b, sizeof b, x);
    tr_bytes(t, b, n);
}

/* hashing */

static void sha512_2(uint8_t out[64], const void *a, size_t na, const void *b, size_t nb, uint64_t ctr) {
    sha512_ctx ctx;
    sha512_init(&ctx);
    sha512_update(&ctx, a, na);
    sha512_update(&ctx, b, nb);
    if (ctr) {
        uint8_t c[8];
        for (int i = 0; i < 8; i++) c[i] = (uint8_t)(ctr >> (8 * i));
        sha512_update(&ctx, c, 8);
    }
    sha512_final(&ctx, out);
}

static void hash_to_fr_ctr(mclBnFr *out, const char *dst, const transcript_t *t, uint64_t ctr) {
    transcript_t d;
    tr_init(&d);
    tr_bytes(&d, dst, strlen(dst));
    uint8_t h[64];
    sha512_2(h, d.buf, d.len, t->buf, t->len, ctr);
    tr_free(&d);
    mclBnFr_setLittleEndianMod(out, h, 64);
}

void hash_to_fr(mclBnFr *out, const char *dst, const transcript_t *t) {
    hash_to_fr_ctr(out, dst, t, 0);
}

void hash_to_fr_nonzero(mclBnFr *out, const char *dst, const transcript_t *t) {
    uint64_t ctr = 0;
    do {
        hash_to_fr_ctr(out, dst, t, ctr++);
    } while (mclBnFr_isZero(out));
}

void hash_to_g1(mclBnG1 *out, const char *dst, const void *msg, size_t n) {
    if (mclBnG1_hashAndMapToWithDst(out, msg, n, dst, strlen(dst)) != 0) {
        fprintf(stderr, "hash_to_g1 failed\n");
        exit(1);
    }
}

void hash_to_g2(mclBnG2 *out, const char *dst, const void *msg, size_t n) {
    if (mclBnG2_hashAndMapToWithDst(out, msg, n, dst, strlen(dst)) != 0) {
        fprintf(stderr, "hash_to_g2 failed\n");
        exit(1);
    }
}

/* randomness */

void rand_bytes(uint8_t *buf, size_t n) {
    while (n > 0) {
        size_t k = n < 256 ? n : 256; /* getentropy max is 256 bytes */
        if (getentropy(buf, k) != 0) {
            fprintf(stderr, "getentropy failed\n");
            exit(1);
        }
        buf += k;
        n -= k;
    }
}

/* 64 random bytes mod p. mclBnFr_setByCSPRNG is not used because it is not
   uniform (values >= p get their top bit cleared instead of being resampled). */
void fr_rand(mclBnFr *x) {
    uint8_t buf[64];
    rand_bytes(buf, sizeof buf);
    if (mclBnFr_setLittleEndianMod(x, buf, sizeof buf) != 0) {
        fprintf(stderr, "fr_rand failed\n");
        exit(1);
    }
}

void fr_rand_nonzero(mclBnFr *x) {
    do fr_rand(x);
    while (mclBnFr_isZero(x));
}

/* helpers */

void pairing_product(mclBnGT *out, const mclBnG1 *a, const mclBnG2 *b, size_t n) {
    mclBnGT ml;
    mclBn_millerLoopVec(&ml, a, b, n);
    mclBn_finalExp(out, &ml);
}

int pairing_product_is_one(const mclBnG1 *a, const mclBnG2 *b, size_t n) {
    mclBnGT e;
    pairing_product(&e, a, b, n);
    return mclBnGT_isOne(&e);
}

/* mulVec can modify its input points, so copy them first */
void g1_multiexp(mclBnG1 *out, const mclBnG1 *base, const mclBnFr *exp, size_t n) {
    mclBnG1 tmp[16];
    mclBnG1 *b = n <= 16 ? tmp : malloc(n * sizeof(mclBnG1));
    memcpy(b, base, n * sizeof(mclBnG1));
    mclBnG1_mulVec(out, b, exp, n);
    if (b != tmp) free(b);
}

void g2_multiexp(mclBnG2 *out, const mclBnG2 *base, const mclBnFr *exp, size_t n) {
    mclBnG2 tmp[16];
    mclBnG2 *b = n <= 16 ? tmp : malloc(n * sizeof(mclBnG2));
    memcpy(b, base, n * sizeof(mclBnG2));
    mclBnG2_mulVec(out, b, exp, n);
    if (b != tmp) free(b);
}

void fr_inv(mclBnFr *out, const mclBnFr *x) {
    mclBnFr_inv(out, x);
}

/* setup: generators from hash-to-curve, so log_g h is unknown */
void params_setup(params_t *pp) {
    const char *dst = "IHNIBS-V01-BLS12381-generators";
    hash_to_g1(&pp->g, dst, "g", 1);
    hash_to_g1(&pp->h, dst, "h", 1);
    hash_to_g2(&pp->gt, dst, "g~", 2);

    uint8_t buf[256];
    size_t n = 0;
    n += mclBnG1_serialize(buf + n, sizeof buf - n, &pp->g);
    n += mclBnG1_serialize(buf + n, sizeof buf - n, &pp->h);
    n += mclBnG2_serialize(buf + n, sizeof buf - n, &pp->gt);
    sha256(pp->digest, buf, n);
}

/* registration proof */

static void hr(mclBnFr *c, const params_t *pp, const mclBnG1 *pk, const mclBnG1 *T) {
    transcript_t t;
    tr_init(&t);
    tr_bytes(&t, pp->digest, 32);
    tr_g1(&t, pk);
    tr_g1(&t, T);
    hash_to_fr(c, "IHNIBS-V01-HR", &t);
    tr_free(&t);
}

/* RKeyGen: pkR = g^(1/alpha), TR = pkR^aR, cR = HR(pp, pkR, TR), zR = aR - cR*alpha */
void rkeygen(recipient_t *r, const params_t *pp) {
    mclBnFr inv_a, a, tmp;
    mclBnG1 T;
    fr_rand_nonzero(&r->alpha);
    fr_inv(&inv_a, &r->alpha);
    mclBnG1_mul(&r->pk, &pp->g, &inv_a);
    fr_rand(&a);
    mclBnG1_mul(&T, &r->pk, &a);
    hr(&r->c, pp, &r->pk, &T);
    mclBnFr_mul(&tmp, &r->c, &r->alpha);
    mclBnFr_sub(&r->z, &a, &tmp);
}

/* eq. (2): cR == HR(pp, pkR, pkR^zR g^cR) */
int verify_registration(const params_t *pp, const mclBnG1 *pk, const mclBnFr *c, const mclBnFr *z) {
    if (mclBnG1_isZero(pk)) return 0;
    mclBnG1 base[2] = {*pk, pp->g};
    mclBnFr exp[2] = {*z, *c};
    mclBnG1 T;
    g1_multiexp(&T, base, exp, 2);
    mclBnFr c2;
    hr(&c2, pp, pk, &T);
    return mclBnFr_isEqual(c, &c2);
}
