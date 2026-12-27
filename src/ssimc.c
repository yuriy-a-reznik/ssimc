/*!
 *  \file       ssimc.c
 *  \brief      SSIMC - a compander for SSIM image quality metric. Implementation of the two filters.
 *
 *  \details
 *  This file implements the compander of the paper
 *
 *      Y. A. Reznik, "SSIM-Inspired Compander for Image Coding", 2026.
 *
 *  The compander is a pair of filters around a codec that is optimized for PSNR:
 *
 *      image -> companding filter -> companded image -> encoder, decoder -> reconstruction filter -> decoded image
 *
 *  The reconstruction filter
 *  -------------------------
 *
 *  The reconstruction filter maps a companded image z to an image x. For every pixel it computes
 *
 *      l  = W_L[z]                             low-pass band of the companded image
 *      h  = z - l                              high-pass band of the companded image
 *      S2 = W[h^2] - (W[h])^2                  local variance of the high-pass band
 *      nu:  (nu^2 - 1) / nu^(2 alpha) = 2 S2   normalizer
 *      E  = r0 (W[nu^-2])^(-alpha / 2)         gain
 *      x  = psi^-1(l) + E h                    image
 *
 *  Here W is the 11 x 11 window of SSIM, W_L is a Gaussian low-pass filter with the standard deviation of
 *  3 pixels, and psi^-1 is the inverse of the map of the local mean
 *
 *      psi(mu) = c_L mu + asinh(mu sqrt(2 / C1)) / sqrt(2),    c_L = sqrt(q_L) / r0.
 *
 *  The constants are C1 = (0.01 * 255)^2 and C2 = (0.03 * 255)^2 of SSIM, r0 = sqrt(C2), the exponent
 *  alpha = 0.7 and the weight q_L = 0.1.
 *
 *  A sample of the companded image has the value 16 + 14 z, rounded to 8 bits. A flat area of the pixel value
 *  0 then has the sample value 16, and a flat area of the pixel value 255 has the sample value 219. The sample
 *  values below 16 and above 219 are margins for the overshoots of the companded image at strong edges and for
 *  the coding error.
 *
 *  The companding filter
 *  ---------------------
 *
 *  The companding filter is the inverse of the reconstruction filter. For an image x it finds the companded
 *  image z that the reconstruction filter maps to this image. It has no formulas of its own. It takes the
 *  samples of the image as the first companded image. Every pass calls the reconstruction filter with the
 *  current companded image, compares its output with the image, and corrects the companded image:
 *
 *      e = (output of the reconstruction filter) - x       error of the image
 *      g = max(E, 1 / psi')                                divisor: the larger slope of the reconstruction filter
 *      z = z - beta e / g                                  next companded image, with the step beta = 1/2
 *
 *  The iteration ends with the first pass in which the largest error of a pixel is at most the tolerance
 *  epsilon, or at the limit n_max of the number of passes. Both are arguments of ssimc_compand(). They trade
 *  its running time against the accuracy of the inverse, and the reconstruction filter does not depend on
 *  them. The default values are epsilon = 1/16 of a pixel value and n_max = 100.
 *
 *  Implementation
 *  --------------
 *
 *  All pixel arithmetic is in 32-bit integers, row by row. The three functions of one variable in the
 *  formulas above (the weight nu^-2, the gain E and the map psi^-1) are look-up tables. Floating point is
 *  used only to fill these tables.
 *
 *  The code assumes an int of 32 bits, an arithmetic right shift of negative numbers, and an integer
 *  division that truncates. In the comments, Qn stands for a number with n fractional bits.
 *
 *  \version    2.1
 *  \date       December 2026
 *  \author     Yuriy A. Reznik <yreznik@mit.edu>
 *  \copyright  (C) 2026 Yuriy A. Reznik.
 *  \license    MIT License (see the LICENSE file).
 */

#include <math.h>
#include <stdlib.h>

#include "ssimc.h"

/* ********************************************************************************************** */
/*  Parameters                                                                                    */
/* ********************************************************************************************** */

/* Parameters of the compander: */
#define C1          6.5025          /* constants of SSIM for 8-bit images */
#define C2          58.5225
#define ALPHA       0.7             /* exponent alpha of the gain */
#define Q_L         0.1             /* weight q_L of the low-pass band */
#define SCALE       14.             /* a sample of the companded image has the value OFFSET + SCALE * z */
#define OFFSET      16.
#define NU2_MAX     556.6           /* largest nu^2 of an 8-bit image: 1 + 2 * 127.5^2 / C2 */

/* Parameter of the iteration of the companding filter: */
#define STEP        1024            /* step beta, Q11: 1/2 */

/* Parameters of the implementation: */
#define NL          10              /* half-length of the filter W_L */
#define NW          5               /* half-length of the window W */
#define R           (2 * NW + 1)    /* number of rows kept in the row buffers */

/* Filters, Q10, from the center to one side. The sum of all 2n+1 coefficients is 1024. */
static const int WL[NL + 1] = {136, 129, 109, 83, 56, 34, 18, 9, 4, 1, 1};
static const int W[NW + 1] = {272, 218, 112, 37, 8, 1};

/*! Compander for images of one size: tables and work memory. */
struct ssimc {
    int     width, height;              /* dimensions of the images */
    int     psi_inv[(255 << 7) + 65];   /* map psi^-1 of the low-pass band, Q8, for l in Q7 */
    int     nu2_inv[1 << 14];           /* weight nu^-2, Q20, for the local variance of the samples in Q4 */
    int     gain[(1 << 14) + 2];        /* gain E / SCALE, Q12, for W[nu^-2] in Q14 */
    int    *z;                          /* companded image, Q7: height rows */
    int    *l, *h, *h2, *u;             /* l, h, h^2 and nu^-2: the last R rows of each */
    int    *a, *b, *row;                /* outputs of filters, and one row with margins of NL samples */
};

/* ********************************************************************************************** */
/*  Tables and memory                                                                             */
/* ********************************************************************************************** */

/*!
 *  \brief      Fill the tables. Each equation is solved by Newton's method from the previous entry.
 *
 *  \param[out] c       Compander that receives the tables.
 */
static void fill_tables(ssimc* c)
{
    double r0 = sqrt(C2), cl = sqrt(Q_L) / r0, k = sqrt(2. / C1);
    double u, mu = 0., nu2 = 1.;
    int i, j;

    /* map psi^-1: the solution mu of psi(mu) = |l - OFFSET| / SCALE, with the sign of l - OFFSET */
    for (i = 0; i < (255 << 7) + 65; i++) {
        u = fabs(i / 128. - OFFSET) / SCALE;
        for (j = 0; j < 8; j++)
            mu -= (cl * mu + log(k * mu + sqrt(k * mu * k * mu + 1.)) / sqrt(2.) - u) / (cl + 1. / sqrt(2. * mu * mu + C1));
        c->psi_inv[i] = (int)floor((i < OFFSET * 128 ? -mu : mu) * 256. + 0.5);
    }

    /* weight nu^-2: the solution nu^2 of (nu^2 - 1) / nu^(2 alpha) = 2 S2 */
    for (i = 0; i < 1 << 14; i++) {
        u = 2. * (i + 0.5) / 16. / (SCALE * SCALE);
        for (j = 0; j < 8 && nu2 < NU2_MAX; j++)
            nu2 -= (nu2 - 1. - u * pow(nu2, ALPHA)) / (1. - ALPHA * u * pow(nu2, ALPHA - 1.));
        if (nu2 > NU2_MAX) nu2 = NU2_MAX;
        c->nu2_inv[i] = (int)floor((1 << 20) / nu2 + 0.5);
    }

    /* gain E = r0 (W[nu^-2])^(-alpha / 2), in pixel values per unit of a sample of the companded image */
    for (i = 0; i < (1 << 14) + 2; i++) {
        u = i / 16384.;
        if (u < 1. / NU2_MAX) u = 1. / NU2_MAX;
        c->gain[i] = (int)floor(r0 * pow(u, -ALPHA / 2.) / SCALE * 4096. + 0.5);
    }
}

/*!
 *  \brief      Allocate and initialize a compander for images of a given size.
 *
 *  \details
 *  This is the only memory allocation of the library: the tables, the companded image in int samples, and
 *  47 rows of work memory.
 *
 *  \param[in]  width   Width of the images, from 1 to SSIMC_MAX_SIZE.
 *  \param[in]  height  Height of the images, from 1 to SSIMC_MAX_SIZE.
 *
 *  \return     Pointer to the compander, or NULL if out of memory.
 */
ssimc* ssimc_open(int width, int height)
{
    size_t w = width;
    ssimc* c = (ssimc*)malloc(sizeof(ssimc) + (w * height + 4 * R * w + 3 * w + 2 * NL) * sizeof(int));

    if (c == NULL) return NULL;
    c->width = width;
    c->height = height;
    c->z = (int*)(c + 1);
    c->l = c->z + w * height;
    c->h = c->l + R * w;
    c->h2 = c->h + R * w;
    c->u = c->h2 + R * w;
    c->a = c->u + R * w;
    c->b = c->a + w;
    c->row = c->b + w + NL;
    fill_tables(c);
    return c;
}

/*!
 *  \brief      Free a compander.
 *
 *  \param[in]  c       Compander allocated by ssimc_open().
 */
void ssimc_close(ssimc* c)
{
    free(c);
}

/* ********************************************************************************************** */
/*  The reconstruction filter                                                                     */
/* ********************************************************************************************** */

/*!
 *  \brief      Compute one row of a plane filtered by a symmetric separable filter.
 *
 *  \details
 *  Outside of the plane, the filter uses the nearest sample of the plane. Input samples have at most
 *  21 bits. The output has 10 more fractional bits than the input.
 *
 *  \param[in]  c       Dimensions and work memory.
 *  \param[in]  p       Plane, or a buffer with its last rows.
 *  \param[in]  r       Number of rows in the buffer: row j of the plane is row j % r of the buffer.
 *  \param[in]  y       Row to compute.
 *  \param[in]  f       Coefficients of the filter, Q10, from the center to one side.
 *  \param[in]  n       Half-length of the filter.
 *  \param[out] out     Filtered row.
 */
static void filter(const ssimc* c, const int* p, int r, int y, const int* f, int n, int* out)
{
    int w = c->width, i, k, s;
    int* q = c->row;
    const int *p0, *p1;

    /* vertical filter: */
    p0 = p + (size_t)(y % r) * w;
    for (i = 0; i < w; i++) q[i] = f[0] * p0[i] + 512;
    for (k = 1; k <= n; k++) {
        p0 = p + (size_t)((y > k ? y - k : 0) % r) * w;
        p1 = p + (size_t)((y + k < c->height ? y + k : c->height - 1) % r) * w;
        for (i = 0; i < w; i++) q[i] += f[k] * (p0[i] + p1[i]);
    }
    for (i = 0; i < w; i++) q[i] >>= 10;
    for (k = 1; k <= n; k++) { q[-k] = q[0]; q[w - 1 + k] = q[w - 1]; }

    /* horizontal filter: */
    for (i = 0; i < w; i++) {
        s = f[0] * q[i];
        for (k = 1; k <= n; k++) s += f[k] * (q[i - k] + q[i + k]);
        out[i] = s;
    }
}

/*!
 *  \brief      Split one row of the companded image into its low-pass band l and its high-pass band h.
 *
 *  \param[in,out]  c   Compander with the companded image in c->z. Receives row y of l, h and h^2.
 *  \param[in]      y   Row of the companded image.
 */
static void split(ssimc* c, int y)
{
    int w = c->width, i;
    const int* z = c->z + (size_t)y * w;
    int *l = c->l + (y % R) * w, *h = c->h + (y % R) * w, *h2 = c->h2 + (y % R) * w;

    filter(c, c->z, c->height, y, WL, NL, l);                       /* W_L[z], Q17 */
    for (i = 0; i < w; i++) {
        l[i] = (l[i] + 512) >> 10;                                  /* Q7 */
        h[i] = z[i] - l[i];                                         /* Q7 */
        h2[i] = (h[i] * h[i] + 512) >> 10;                          /* Q4 */
    }
}

/*!
 *  \brief      Compute the weights nu^-2 of one row from the local variance of the high-pass band.
 *
 *  \param[in,out]  c   Compander with rows y - NW to y + NW of h and h^2. Receives row y of nu^-2.
 *  \param[in]      y   Row of the companded image.
 */
static void weights(ssimc* c, int y)
{
    int w = c->width, i, v;
    int* u = c->u + (y % R) * w;

    filter(c, c->h2, R, y, W, NW, c->a);                            /* W[h^2], Q14 */
    filter(c, c->h, R, y, W, NW, c->b);                             /* W[h], Q17 */
    for (i = 0; i < w; i++) {
        v = (c->b[i] + 512) >> 10;                                  /* Q7 */
        v = (c->a[i] - v * v) >> 10;                                /* local variance of the samples, Q4 */
        u[i] = c->nu2_inv[v < 0 ? 0 : v < 1 << 14 ? v : (1 << 14) - 1];
    }
}

/*!
 *  \brief      Compute the gain and one row of the image: x = psi^-1(l) + E h.
 *
 *  \param[in,out]  c   Compander with row y of l and h, and rows y - NW to y + NW of nu^-2. Receives
 *                      row y of the image in c->a, Q8, and its gain E / SCALE in c->b, Q12.
 *  \param[in]      y   Row of the image.
 */
static void expand(ssimc* c, int y)
{
    int w = c->width, i, j, e;
    const int *l = c->l + (y % R) * w, *h = c->h + (y % R) * w;

    filter(c, c->u, R, y, W, NW, c->a);                             /* W[nu^-2], Q30 */
    for (i = 0; i < w; i++) {
        j = c->a[i] >> 16;                                          /* gain: the table, interpolated linearly */
        e = c->gain[j] - (((c->gain[j] - c->gain[j + 1]) * ((c->a[i] >> 8) & 255)) >> 8);
        c->a[i] = c->psi_inv[l[i]] + ((e * h[i] + 1024) >> 11);
        c->b[i] = e;
    }
}

/*!
 *  \brief      Advance the reconstruction filter by one row.
 *
 *  \details
 *  The rows of the companded image c->z enter one after another, y = 0, 1, ..., height + 2 NW - 1. The
 *  weights nu^-2 follow NW rows behind the two bands, and the image follows NW rows behind the weights.
 *
 *  \param[in,out]  c   Compander with the companded image in c->z.
 *  \param[in]      y   Row that enters the filter.
 *
 *  \return     1 if row y - 2 NW of the image is ready in c->a, with its gain in c->b, and 0 otherwise.
 */
static int reconstruct_row(ssimc* c, int y)
{
    if (y < c->height) split(c, y);
    if (y >= NW && y < c->height + NW) weights(c, y - NW);
    if (y < 2 * NW) return 0;
    expand(c, y - 2 * NW);
    return 1;
}

/*!
 *  \brief      Reconstruction filter: companded image to image. It is applied after the decoder.
 *
 *  \param[in,out]  c       Compander.
 *  \param[in]      cimage  Decoded companded image: width x height samples, row by row.
 *  \param[out]     image   Array to receive the image, of the same size. It may be the array cimage.
 */
void ssimc_reconstruct(ssimc* c, const unsigned char* cimage, unsigned char* image)
{
    size_t k, n = (size_t)c->width * c->height;
    int w = c->width, y, i, v;
    unsigned char* x;

    for (k = 0; k < n; k++) c->z[k] = cimage[k] << 7;
    for (y = 0; y < c->height + 2 * NW; y++) {
        if (!reconstruct_row(c, y)) continue;

        /* round the row to 8 bits: */
        x = image + (size_t)(y - 2 * NW) * w;
        for (i = 0; i < w; i++) {
            v = (c->a[i] + 128) >> 8;
            x[i] = (unsigned char)(v < 0 ? 0 : v > 255 ? 255 : v);
        }
    }
}

/* ********************************************************************************************** */
/*  The companding filter                                                                         */
/* ********************************************************************************************** */

/*!
 *  \brief      Companding filter: image to companded image. It is applied before the encoder.
 *
 *  \details
 *  The filter finds the companded image that the reconstruction filter maps to the image. It starts from the
 *  image. Every pass runs the reconstruction filter on the current companded image, and corrects the companded
 *  image by the error of the output. The correction of a sample is the error of the pixel times the step,
 *  divided by the larger of two slopes of the reconstruction filter: the gain E of the high-pass band, and the
 *  slope 1 / psi' of the low-pass band. A row is corrected after all rows that depend on it have entered the
 *  reconstruction filter, so every pass sees the companded image of the previous pass.
 *
 *  \param[in,out]  c           Compander.
 *  \param[in]      image       Image: width x height luma samples, row by row.
 *  \param[out]     cimage      Array to receive the companded image, of the same size. It may be the array image.
 *  \param[in]      tolerance   Largest error of a pixel at which the iteration ends, in pixel values.
 *  \param[in]      max_passes  Limit of the number of passes. At least one pass is made.
 *
 *  \return     Number of passes made.
 */
int ssimc_compand(ssimc* c, const unsigned char* image, unsigned char* cimage, double tolerance, int max_passes)
{
    size_t k, n = (size_t)c->width * c->height;
    int w = c->width, passes, max, y, r, i, e, g, v;
    const unsigned char* x;
    const int* l;
    int* z;

    /* the iteration starts from the samples of the image: */
    for (k = 0; k < n; k++) c->z[k] = image[k] << 7;

    for (passes = 1; ; passes++) {
        max = 0;
        for (y = 0; y < c->height + 2 * NW; y++) {
            if (!reconstruct_row(c, y)) continue;

            /* compare the row with the image, and correct the row of the companded image: */
            r = y - 2 * NW;
            x = image + (size_t)r * w; z = c->z + (size_t)r * w; l = c->l + (r % R) * w;
            for (i = 0; i < w; i++) {
                e = c->a[i] - (x[i] << 8);                                      /* error of the pixel, Q8 */
                if (abs(e) > max) max = abs(e);
                g = (c->psi_inv[l[i] + 64] - c->psi_inv[l[i]]) << 5;            /* slope 1 / psi', Q12 */
                if (c->b[i] > g) g = c->b[i];                                   /* the larger of the two slopes */
                v = z[i] - e * STEP / g;                                        /* next sample of the companded image, Q7 */
                z[i] = v < 0 ? 0 : v > 255 << 7 ? 255 << 7 : v;
            }
        }
        if (max <= tolerance * 256. || passes >= max_passes) break;             /* the errors are in Q8 */
    }

    /* round the companded image to 8 bits: */
    for (k = 0; k < n; k++) cimage[k] = (unsigned char)((c->z[k] + 64) >> 7);
    return passes;
}
