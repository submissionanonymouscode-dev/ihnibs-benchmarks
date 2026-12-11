/* SHA-256 and SHA-512 (FIPS 180-4) */
#ifndef SHA2_H
#define SHA2_H

#include <stddef.h>
#include <stdint.h>

void sha256(uint8_t out[32], const void *data, size_t n);

typedef struct {
    uint64_t h[8];
    uint8_t buf[128];
    size_t buflen;
    uint64_t total;
} sha512_ctx;

void sha512_init(sha512_ctx *ctx);
void sha512_update(sha512_ctx *ctx, const void *data, size_t n);
void sha512_final(sha512_ctx *ctx, uint8_t out[64]);

#endif
