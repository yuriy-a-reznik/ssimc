/*!
 *  \file       test_ssimc.c
 *  \brief      SSIMC - a compander for SSIM image quality metric. Self-test: round trips of synthetic images.
 *
 *  \details
 *  For images of several sizes and kinds, the test applies the companding filter and then the reconstruction
 *  filter, without coding. It reports the number of passes of the companding filter and the largest error
 *  of a pixel after the round trip. A case passes if this error is within the limit for its kind of image,
 *  and if both filters give the same output when they work in place.
 *
 *  The test also computes a checksum of all companded and reconstructed images, and compares it with the
 *  checksum of the reference build. The filters work in integers, so the checksums are equal unless an entry
 *  of the tables, which are filled in floating point, is rounded differently.
 *
 *  The test exits with status 0 when every case passes and the checksum is that of the reference build, and
 *  with status 1 otherwise.
 *
 *  \version    2.1
 *  \date       December 2026
 *  \author     Yuriy A. Reznik <yreznik@mit.edu>
 *  \copyright  (C) 2026 Yuriy A. Reznik.
 *  \license    MIT License (see the LICENSE file).
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ssimc.h"

/*! Checksum of all companded and reconstructed images of the reference build. */
#define REFERENCE 0xbb300f90UL

/*!
 *  \brief      Generate a test image. All kinds are computed in integers.
 *
 *  \param[in]  kind    0: black, 1: white, 2: ramp, 3: texture on a ramp, 4: black and white squares, 5: noise.
 *  \param[in]  width   Width of the image.
 *  \param[in]  height  Height of the image.
 *  \param[out] x       Image.
 */
static void generate(int kind, int width, int height, unsigned char* x)
{
    unsigned long seed = 1;
    int i, j, v, t;

    for (j = 0; j < height; j++) for (i = 0; i < width; i++) {
        v = 255 * i / width;
        if (kind == 0) v = 0;
        if (kind == 1) v = 255;
        if (kind == 3) { t = i * j / 8 % 64; v = v * (192 + 2 * (t < 32 ? t : 63 - t)) / 256; }
        if (kind == 4) v = (i / 8 + j / 8) % 2 * 255;
        if (kind == 5) { seed = (seed * 1103515245UL + 12345UL) & 0x7fffffffUL; v = (int)(seed >> 16) & 255; }
        *x++ = (unsigned char)v;
    }
}

/*!
 *  \brief      Add an array of samples to a checksum (FNV-1a, 32 bits).
 *
 *  \param[in]  sum     Checksum so far.
 *  \param[in]  x       Samples.
 *  \param[in]  n       Number of samples.
 *
 *  \return     Checksum with the samples added.
 */
static unsigned long checksum(unsigned long sum, const unsigned char* x, size_t n)
{
    size_t i;

    for (i = 0; i < n; i++) sum = ((sum ^ x[i]) * 16777619UL) & 0xffffffffUL;
    return sum;
}

/*!
 *  \brief      The main program.
 *
 *  \return     0 if all cases pass and the checksum is that of the reference build, and 1 otherwise.
 */
int main(void)
{
    static const int size[][2] = {{352, 240}, {97, 61}, {8, 200}, {200, 8}, {1, 1}};
    static const int limit[] = {0, 1, 1, 1, 2, 4};      /* largest error of a pixel, for every kind of image */
    unsigned long sum = 2166136261UL;
    unsigned char *x, *z, *y, *t;
    int s, kind, d, max, passes, same, failed = 0;
    size_t i, n;
    ssimc* c;

    printf("  size     image  passes  largest error  in place  result\n");
    printf("  -------  -----  ------  -------------  --------  ------\n");
    for (s = 0; s < 5; s++) {
        n = (size_t)size[s][0] * size[s][1];
        c = ssimc_open(size[s][0], size[s][1]);
        x = (unsigned char*)malloc(4 * n);
        if (c == NULL || x == NULL) { printf("out of memory\n"); return 1; }
        z = x + n; y = z + n; t = y + n;
        for (kind = 0; kind < 6; kind++) {

            /* round trip: image -> companded image -> image */
            generate(kind, size[s][0], size[s][1], x);
            passes = ssimc_compand(c, x, z, SSIMC_TOLERANCE, SSIMC_MAX_PASSES);
            ssimc_reconstruct(c, z, y);
            max = 0;
            for (i = 0; i < n; i++) { d = abs(x[i] - y[i]); if (d > max) max = d; }

            /* the same with the output in the array of the input: */
            memcpy(t, x, n);
            ssimc_compand(c, t, t, SSIMC_TOLERANCE, SSIMC_MAX_PASSES);
            same = !memcmp(t, z, n);
            ssimc_reconstruct(c, t, t);
            same &= !memcmp(t, y, n);

            sum = checksum(checksum(sum, z, n), y, n);
            d = max <= limit[kind] && same;
            printf("  %3dx%-3d  %5d  %6d  %13d  %8s  %s\n", size[s][0], size[s][1], kind, passes, max, same ? "same" : "differs", d ? "pass" : "FAIL");
            failed += !d;
        }
        free(x);
        ssimc_close(c);
    }

    printf("\n  checksum of the companded and reconstructed images: %08lx, reference build: %08lx\n", sum, REFERENCE);
    failed += sum != REFERENCE;
    printf("\nRESULT: %s\n", failed ? "FAIL" : "PASS");
    return failed != 0;
}
