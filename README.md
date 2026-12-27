# SSIMC - a compander for SSIM image quality metric

Version 2.1.

The compander is a pair of filters around an image or video codec that is
optimized for PSNR.  The **companding filter** is applied before the
encoder, and the **reconstruction filter** is applied after the decoder.
With the two filters, the codec approximately maximizes SSIM.  The codec is
not changed, and no side information is sent.

The design is derived in:

> Y. A. Reznik, *"SSIM-Inspired Compander for Image Coding"*, December 2026.

## Command line

```
ssimc -options input output

  -c             compress: original image -> companded image, before the encoder
  -e             expand: companded image -> reconstruction, after the decoder
  -t=tolerance   accuracy of the companding algorithm, default=0.0625
  -n=iterations  limit on the number of its iterations, default=100
  -h             help
```

Input and output are progressive `.y4m` files with 8 bits per sample.  The
luma of every frame is filtered, and the chroma is copied.

The encoder must be set to minimize the squared error, for example by the
option `--tune psnr` of x265.

## Library

```c
#include "ssimc.h"

ssimc* c = ssimc_open(width, height);
ssimc_compand(c, image, cimage, SSIMC_TOLERANCE, SSIMC_MAX_PASSES);     /* before the encoder */
ssimc_reconstruct(c, decoded_cimage, decoded_image);                    /* after the decoder */
ssimc_close(c);
```

The images and the companded images are arrays of 8-bit luma samples, stored
row by row.
The filters are documented in `src/ssimc.c`.

## Building

```sh
make            # builds the program
make test       # builds and runs the self-test
```

The code is in C89 and has no dependencies.  With Visual Studio, open
`build/ssimc/ssimc.slnx`.

## License

MIT, see [LICENSE](LICENSE).
