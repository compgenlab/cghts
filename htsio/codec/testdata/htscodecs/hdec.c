// hdec: decode one htscodecs-compressed buffer from stdin, as htslib does, to
// check cghts's encoders against the reference. See htscodecs_compat_test.go.
// Usage: hdec r4x8|r4x16|arith|tok3|fqz < in > out
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <htscodecs/rANS_static.h>
#include <htscodecs/rANS_static4x16.h>
#include <htscodecs/arith_dynamic.h>
#include <htscodecs/tokenise_name3.h>
#include <htscodecs/fqzcomp_qual.h>
int main(int argc, char **argv) {
    size_t cap = 1 << 20, n = 0; unsigned char *in = malloc(cap); size_t r;
    while ((r = fread(in + n, 1, cap - n, stdin)) > 0) { n += r; if (n == cap) in = realloc(in, cap *= 2); }
    unsigned char *out = NULL; size_t olen = 0; unsigned int ol = 0; uint32_t o32 = 0;
    if (!strcmp(argv[1], "r4x8")) { out = rans_uncompress(in, n, &ol); olen = ol; }
    else if (!strcmp(argv[1], "r4x16")) { out = rans_uncompress_4x16(in, n, &ol); olen = ol; }
    else if (!strcmp(argv[1], "arith")) { out = arith_uncompress(in, n, &ol); olen = ol; }
    else if (!strcmp(argv[1], "tok3")) { out = tok3_decode_names(in, n, &o32); olen = o32; }
    else if (!strcmp(argv[1], "fqz")) { int *lens = NULL; out = (unsigned char *)fqz_decompress((char *)in, n, &olen, NULL, 0); }
    if (!out) { fprintf(stderr, "htscodecs: decode failed\n"); return 1; }
    fwrite(out, 1, olen, stdout);
    return 0;
}
