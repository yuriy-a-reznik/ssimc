/*!
 *  \file       main.c
 *  \brief      SSIMC - a compander for SSIM image quality metric. Command-line program for .y4m files.
 *
 *  \details
 *  Usage:
 *
 *      ssimc -options input output
 *
 *  The input and the output are .y4m files with 8 bits per sample. With the option -c the program applies the
 *  companding filter, and with the option -e it applies the reconstruction filter. The filter is applied to
 *  the luma plane of every frame, and the chroma planes are copied. All options are listed by ssimc -h.
 *
 *  The program checks the options and the input file. If the file is not of a supported kind, it prints a
 *  message that explains why, and exits with status 1.
 *
 *  \version    2.1
 *  \date       December 2026
 *  \author     Yuriy A. Reznik <yreznik@mit.edu>
 *  \copyright  (C) 2026 Yuriy A. Reznik.
 *  \license    MIT License (see the LICENSE file).
 */

#include <limits.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ssimc.h"

/*! Command line. */
typedef struct {
    int         mode;                   /* 'c': compress, 'e': expand, 'h': help */
    double      tolerance;              /* parameters of the companding algorithm */
    int         max_passes;
    const char *input, *output;         /* names of the files */
} command;

/*! Format of the frames of a .y4m file. */
typedef struct {
    int         width, height;          /* dimensions of the luma plane */
    size_t      size;                   /* number of bytes in a frame, all planes */
} format;

/*!
 *  \brief      Print an error message.
 *
 *  \param[in]  message     Message, a format string of printf(), followed by its arguments.
 *
 *  \return     0, so that a function which reports success by 1 can end with this call.
 */
static int error(const char* message, ...)
{
    va_list args;

    fprintf(stderr, "ssimc: ");
    va_start(args, message);
    vfprintf(stderr, message, args);
    va_end(args);
    fprintf(stderr, "\n");
    return 0;
}

/*!
 *  \brief      Print the usage screen.
 */
static void usage(void)
{
    printf(
        "SSIMC - a compander for SSIM image quality metric, version 2.1\n"
        "\n"
        "Usage:\n"
        "  ssimc -options input output\n"
        "\n"
        "Options:\n"
        "  -c             compress: input is the original image, and output is its\n"
        "                 companded version\n"
        "  -e             expand: input is a companded image, and output is its\n"
        "                 reconstruction\n");
    printf(
        "  -t=tolerance   accuracy of the companding algorithm: it stops when the\n"
        "                 largest error of a pixel is at most this value, default=%g\n"
        "  -n=iterations  limit on the number of iterations of the companding algorithm,\n"
        "                 default=%d\n"
        "  -h             print this screen\n"
        "\n", SSIMC_TOLERANCE, SSIMC_MAX_PASSES);
    printf(
        "Input and output are progressive .y4m files with 8 bits per sample, in the\n"
        "format 4:2:0, 4:2:2, 4:4:4, 4:1:1 or mono. The luma of every frame is filtered,\n"
        "and the chroma is copied.\n"
        "\n"
        "Examples:\n"
        "  ssimc -c image.y4m companded.y4m\n"
        "  ssimc -c -t=0.25 -n=50 image.y4m companded.y4m\n"
        "  ssimc -e companded.y4m reconstructed.y4m\n");
}

/*!
 *  \brief      Parse the command line.
 *
 *  \param[in]      argc    Number of arguments.
 *  \param[in]      argv    Arguments.
 *  \param[in,out]  cmd     Command line, with the default values of the options on entry.
 *
 *  \return     1 if the command line is valid. Otherwise the function prints an error message and returns 0.
 */
static int parse_command(int argc, char** argv, command* cmd)
{
    const char* s;
    char* end;
    long n;
    int i, limits = 0;

    /* options: */
    for (i = 1; i < argc && argv[i][0] == '-'; i++) {
        s = argv[i];
        if (!strcmp(s, "-h")) {
            cmd->mode = 'h';
            return 1;
        } else if (!strcmp(s, "-c") || !strcmp(s, "-e")) {
            if (cmd->mode && cmd->mode != s[1]) return error("please use one of the options -c and -e at a time");
            cmd->mode = s[1];
        } else if (!strncmp(s, "-t=", 3)) {
            cmd->tolerance = strtod(s + 3, &end);
            if (end == s + 3 || *end || !(cmd->tolerance >= 0.))
                return error("%s: please give the tolerance as a number, 0 or larger", s);
            limits = 1;
        } else if (!strncmp(s, "-n=", 3)) {
            n = strtol(s + 3, &end, 10);
            if (end == s + 3 || *end || n < 1 || n > INT_MAX)
                return error("%s: please give the number of iterations as an integer, 1 or larger", s);
            cmd->max_passes = (int)n;
            limits = 1;
        } else return error("%s is not among the options, please see ssimc -h", s);
    }
    if (!cmd->mode) return error("please choose the option -c or -e, see ssimc -h for help");
    if (cmd->mode == 'e' && limits) return error("the options -t and -n apply to -c, please remove them for -e");

    /* files: */
    if (argc - i != 2) return error("please give the names of the input file and the output file after the options");
    cmd->input = argv[i];
    cmd->output = argv[i + 1];
    if (!strcmp(cmd->input, cmd->output)) return error("please use different files for the input and the output");
    return 1;
}

/*!
 *  \brief      Parse the header line of a .y4m file, and check that the program supports the file.
 *
 *  \param[in]  name    Name of the file, for the error messages.
 *  \param[in]  s       Header line.
 *  \param[out] f       Format of the frames.
 *
 *  \return     1 if the file is supported. Otherwise the function prints an error message and returns 0.
 */
static int parse_header(const char* name, const char* s, format* f)
{
    static const char* const known[] = {"420", "420jpeg", "420mpeg2", "420paldv", "422", "444", "411", "mono"};
    static const int dx[] = {2, 2, 2, 2, 2, 1, 4, 0}, dy[] = {2, 2, 2, 2, 1, 1, 1, 0};
    char chroma[32] = "420", interlacing = 'p';
    const char* bits;
    long w = 0, h = 0;
    int k;

    if (strncmp(s, "YUV4MPEG2", 9)) return error("%s does not look like a .y4m file, please check the input", name);
    if (strchr(s, '\n') == NULL)
        return error("the header of %s is incomplete or longer than expected, please check the file", name);

    /* read the parameters that describe the frames: */
    while ((s = strchr(s, ' ')) != NULL) {
        s++;
        if (*s == 'W') w = strtol(s + 1, NULL, 10);
        if (*s == 'H') h = strtol(s + 1, NULL, 10);
        if (*s == 'I') interlacing = s[1];
        if (*s == 'C') sscanf(s + 1, "%31s", chroma);
    }

    /* dimensions: */
    if (w < 1 || h < 1)
        return error("the header of %s does not give the width and height of the frames, please check the file", name);
    if (w > SSIMC_MAX_SIZE || h > SSIMC_MAX_SIZE)
        return error("%s has frames of %ld x %ld pixels. This program works with frames up to %d x %d, please use a smaller size",
                     name, w, h, SSIMC_MAX_SIZE, SSIMC_MAX_SIZE);

    /* order of the rows: */
    if (interlacing == 't' || interlacing == 'b' || interlacing == 'm')
        return error("%s is interlaced. This program works with progressive files, please deinterlace it first", name);

    /* number of bits, as in 420p10 or mono10, and format of the chroma: */
    bits = strncmp(chroma, "mono", 4) ? strchr(chroma, 'p') : chroma + 3;
    if (bits != NULL && atoi(bits + 1) > 8)
        return error("%s has %d bits per sample. This program works with 8 bits per sample, please convert it first",
                     name, atoi(bits + 1));
    for (k = 0; k < 8 && strcmp(chroma, known[k]); k++) ;
    if (k == 8)
        return error("%s has the format %s. This program works with 420, 422, 444, 411 and mono, please convert it first",
                     name, chroma);

    /* size of a frame: the luma plane and two chroma planes */
    f->width = (int)w;
    f->height = (int)h;
    f->size = (size_t)w * h;
    if (dx[k]) f->size += (size_t)2 * ((w + dx[k] - 1) / dx[k]) * ((h + dy[k] - 1) / dy[k]);
    return 1;
}

/*!
 *  \brief      The main program.
 *
 *  \param[in]  argc    Number of arguments.
 *  \param[in]  argv    Arguments: options, the name of the input file and the name of the output file.
 *
 *  \return     0 if all frames were processed, and 1 otherwise.
 */
int main(int argc, char** argv)
{
    FILE *in, *out;
    ssimc* c;
    command cmd = {0, SSIMC_TOLERANCE, SSIMC_MAX_PASSES, NULL, NULL};
    format f = {0, 0, 0};
    unsigned char* frame;
    char line[1024];
    double passes = 0.;
    int frames = 0, ok = 1;

    /* parse the command line: */
    if (argc == 1) { usage(); return 1; }
    if (!parse_command(argc, argv, &cmd)) return 1;
    if (cmd.mode == 'h') { usage(); return 0; }

    /* open the input, and check that it is supported: */
    if ((in = fopen(cmd.input, "rb")) == NULL) { error("could not open %s, please check its name", cmd.input); return 1; }
    if (fgets(line, sizeof(line), in) == NULL) { error("%s appears to be empty, please check it", cmd.input); return 1; }
    if (!parse_header(cmd.input, line, &f)) return 1;

    /* allocate memory, create the output, and copy the header: */
    c = ssimc_open(f.width, f.height);
    frame = (unsigned char*)malloc(f.size);
    if (c == NULL || frame == NULL) { error("there is not enough memory for this frame size"); return 1; }
    if ((out = fopen(cmd.output, "wb")) == NULL) { error("could not create %s, please check its name", cmd.output); return 1; }
    fputs(line, out);

    /* filter the luma of every frame in place. The luma is the first plane, and the other planes are copied: */
    while (ok && fgets(line, sizeof(line), in) != NULL) {
        frames++;
        if (strncmp(line, "FRAME", 5) || strchr(line, '\n') == NULL) {
            ok = error("%s appears to be damaged at frame %d: its FRAME line was not found", cmd.input, frames);
        } else if (fread(frame, 1, f.size, in) != f.size) {
            ok = error("%s ends inside frame %d, it may have been cut off", cmd.input, frames);
        } else {
            if (cmd.mode == 'c') passes += ssimc_compand(c, frame, frame, cmd.tolerance, cmd.max_passes);
            else ssimc_reconstruct(c, frame, frame);
            fputs(line, out);
            ok = fwrite(frame, 1, f.size, out) == f.size;
        }
    }
    if (!frames) ok = error("%s has a header but no frames, please check it", cmd.input);
    if (ferror(out) | fclose(out)) ok = error("could not write %s, please check the free space on the disk", cmd.output);

    /* report the work done: */
    if (ok) {
        printf("%d x %d pixels, frames: %d", f.width, f.height, frames);
        if (cmd.mode == 'c') printf(", iterations per frame: %.1f", passes / frames);
        printf("\n");
    }

    free(frame);
    ssimc_close(c);
    fclose(in);
    return ok ? 0 : 1;
}
