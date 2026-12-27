/*!
 *  \file       ssimc.h
 *  \brief      SSIMC - a compander for SSIM image quality metric.
 *
 *  \details
 *  This library implements the compander of the paper
 *
 *      Y. A. Reznik, "SSIM-Inspired Compander for Image Coding", 2026.
 *
 *  The compander is a pair of filters around a codec that is optimized for PSNR:
 *
 *      image -> companding filter -> companded image -> encoder, decoder -> reconstruction filter -> decoded image
 *
 *  Images and companded images are arrays of 8-bit luma samples of the same size, stored row by row.
 *  Full documentation of each function accompanies its implementation in ssimc.c.
 *
 *  \version    2.1
 *  \date       December 2026
 *  \author     Yuriy A. Reznik <yreznik@mit.edu>
 *  \copyright  (C) 2026 Yuriy A. Reznik.
 *  \license    MIT License (see the LICENSE file).
 */

#ifndef _SSIMC_H_
#define _SSIMC_H_

#ifdef __cplusplus
extern "C" {
#endif

/*! Largest width and height of an image. The size of the memory then fits in 32 bits. */
#define SSIMC_MAX_SIZE   16384

/*! Default tolerance of the companding filter: largest error of a pixel at which the iteration ends, in pixel values. */
#define SSIMC_TOLERANCE  0.0625

/*! Default limit of the number of passes of the companding filter. */
#define SSIMC_MAX_PASSES 100

/*! Compander for images of one size: tables and work memory. */
typedef struct ssimc ssimc;

/*! Allocate and initialize a compander. Returns NULL if out of memory. */
ssimc* ssimc_open(int width, int height);

/*! Free a compander. */
void ssimc_close(ssimc* c);

/*! Companding filter: image -> companded image, before the encoder. Returns the number of passes. */
int ssimc_compand(ssimc* c, const unsigned char* image, unsigned char* cimage, double tolerance, int max_passes);

/*! Reconstruction filter: decoded companded image -> image, after the decoder. */
void ssimc_reconstruct(ssimc* c, const unsigned char* cimage, unsigned char* image);

#ifdef __cplusplus
}
#endif

#endif /* _SSIMC_H_ */
