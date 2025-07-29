#include <system/freq2frame.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fftw3.h>

// --- Start of code integrated from st.c ---

static char *Wisfile = NULL;
static char *Wistemplate = "%s/.fftwis_is_transform";
#define WISLEN 21

static void set_wisfile(void) {
  char *home;

  if (Wisfile)
    return;
  home = getenv("HOME");
  if (home == NULL) {
    home = ".";
  }
  Wisfile = (char *)malloc(strlen(home) + WISLEN + 1);
  sprintf(Wisfile, Wistemplate, home);
}

static void ist(int len, int lo, int hi, float *data, float *result) {
  int i, n, l2;
  float *p;
  FILE *wisdom;
  static int planlen = 0;
  static fftwf_plan p2;
  static fftwf_complex *h, *H;

  if (lo == 0 && hi == 0) {
    hi = len / 2;
  }

  if (len != planlen && planlen > 0) {
    fftwf_destroy_plan(p2);
    fftwf_free(h);
    fftwf_free(H);
    planlen = 0;
  }

  if (planlen == 0) {
    planlen = len;
    h = fftwf_malloc(sizeof(fftwf_complex) * len);
    H = fftwf_malloc(sizeof(fftwf_complex) * len);

    set_wisfile();
    wisdom = fopen(Wisfile, "r");
    if (wisdom) {
      fftwf_import_wisdom_from_file(wisdom);
      fclose(wisdom);
    }

    p2 = fftwf_plan_dft_1d(len, H, h, FFTW_BACKWARD, FFTW_MEASURE);

    wisdom = fopen(Wisfile, "w");
    if (wisdom) {
      fftwf_export_wisdom_to_file(wisdom);
      fclose(wisdom);
    }
  }

  memset(H, 0, sizeof(fftwf_complex) * len);
  p = data;
  for (n = lo; n <= hi; n++) {
    for (i = 0; i < len; i++) {
      H[n][0] += *p++;
      H[n][1] += *p++;
    }
  }

  l2 = (len + 1) / 2;
  for (i = 1; i < l2; i++) {
    H[i][0] /= 2.;
    H[i][1] /= 2.;
  }
  l2 = len / 2 + 1;
  for (i = l2; i < len; i++) {
    H[i][0] = H[len - i][0];
    H[i][1] = -H[len - i][1];
  }

  fftwf_execute(p2);
  p = result;
  for (i = 0; i < len; i++) {
    *p++ = h[i][0] / len;
  }
}

// --- End of code integrated from st.c ---

freq2frame_obj *freq2frame_construct_zero(const unsigned int frameSize,
                                          const unsigned int halfFrameSize) {
  freq2frame_obj *obj;

  obj = (freq2frame_obj *)malloc(sizeof(freq2frame_obj));
  obj->frameSize = frameSize;
  obj->halfFrameSize = halfFrameSize;

  obj->ist_input =
    (float *)malloc(sizeof(float) * halfFrameSize * frameSize * 2);
  obj->ist_result = (float *)malloc(sizeof(float) * frameSize);

  set_wisfile();

  return obj;
}

void freq2frame_destroy(freq2frame_obj *obj) {
  free((void *)obj->ist_input);
  free((void *)obj->ist_result);
  free((void *)obj);
}

void freq2frame_process(freq2frame_obj *obj, const freqs_obj *freqs,
                        frames_obj *frames) {
  unsigned int iSignal, iFreq, iTime;
  float real_val, imag_val;

  for (iSignal = 0; iSignal < frames->nSignals; iSignal++) {
    for (iFreq = 0; iFreq < obj->halfFrameSize; iFreq++) {
      // CORRECTED: Use interleaved indexing to read from the 2D float** array
      real_val = (float)freqs->array[iSignal][2 * iFreq];
      imag_val = (float)freqs->array[iSignal][2 * iFreq + 1];

      for (iTime = 0; iTime < obj->frameSize; iTime++) {
        unsigned int index = (iFreq * obj->frameSize + iTime) * 2;
        obj->ist_input[index] = real_val;
        obj->ist_input[index + 1] = imag_val;
      }
    }

    ist(obj->frameSize, 0, obj->halfFrameSize - 1, obj->ist_input,
        obj->ist_result);

    for (iTime = 0; iTime < obj->frameSize; iTime++) {
      frames->array[iSignal][iTime] = (float)obj->ist_result[iTime];
    }
  }
}
