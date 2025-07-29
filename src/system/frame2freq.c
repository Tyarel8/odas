#include <system/frame2freq.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fftw3.h>

// --- Start of code integrated from st.c ---

static char *Wisfile = NULL;
static char *Wistemplate = "%s/.fftwis_s_transform";
#define WISLEN 20

static void set_wisfile(void) {
  char *home;

  if (Wisfile)
    return;
  home = getenv("HOME");
  if (home == NULL) {
    // Fallback if HOME is not set
    home = ".";
  }
  Wisfile = (char *)malloc(strlen(home) + WISLEN + 1);
  sprintf(Wisfile, Wistemplate, home);
}

static float gauss(int n, int m) {
  return exp(-2. * M_PI * M_PI * m * m / (n * n));
}

static void st(int len, int lo, int hi, float *data, float *result) {
  int i, k, n, l2;
  float s;
  float *p;
  FILE *wisdom;
  static int planlen = 0;
  static float *g;
  static fftwf_plan p1, p2;
  static fftwf_complex *h, *H, *G;

  if (lo == 0 && hi == 0) {
    hi = len / 2;
  }

  if (len != planlen && planlen > 0) {
    fftwf_destroy_plan(p1);
    fftwf_destroy_plan(p2);
    fftwf_free(h);
    fftwf_free(H);
    fftwf_free(G);
    free(g);
    planlen = 0;
  }

  if (planlen == 0) {
    planlen = len;
    h = fftwf_malloc(sizeof(fftwf_complex) * len);
    H = fftwf_malloc(sizeof(fftwf_complex) * len);
    G = fftwf_malloc(sizeof(fftwf_complex) * len);
    g = (float *)malloc(sizeof(float) * len);

    set_wisfile();
    wisdom = fopen(Wisfile, "r");
    if (wisdom) {
      fftwf_import_wisdom_from_file(wisdom);
      fclose(wisdom);
    }

    p1 = fftwf_plan_dft_1d(len, h, H, FFTW_FORWARD, FFTW_MEASURE);
    p2 = fftwf_plan_dft_1d(len, G, h, FFTW_BACKWARD, FFTW_MEASURE);

    wisdom = fopen(Wisfile, "w");
    if (wisdom) {
      fftwf_export_wisdom_to_file(wisdom);
      fclose(wisdom);
    }
  }

  s = 0.;
  memset(h, 0, sizeof(fftwf_complex) * len);
  for (i = 0; i < len; i++) {
    h[i][0] = data[i];
    s += data[i];
  }
  s /= len;

  fftwf_execute(p1);

  l2 = (len + 1) / 2;
  for (i = 1; i < l2; i++) {
    H[i][0] *= 2.;
    H[i][1] *= 2.;
  }
  l2 = len / 2 + 1;
  for (i = l2; i < len; i++) {
    H[i][0] = 0.;
    H[i][1] = 0.;
  }

  p = result;
  n = lo;
  if (n == 0) {
    for (i = 0; i < len; i++) {
      *p++ = s;
      *p++ = 0.;
    }
    n++;
  }

  while (n <= hi) {
    g[0] = gauss(n, 0);
    l2 = len / 2 + 1;
    for (i = 1; i < l2; i++) {
      g[i] = g[len - i] = gauss(n, i);
    }

    for (i = 0; i < len; i++) {
      s = g[i];
      k = n + i;
      if (k >= len)
        k -= len;
      G[i][0] = H[k][0] * s;
      G[i][1] = H[k][1] * s;
    }

    fftwf_execute(p2);
    for (i = 0; i < len; i++) {
      *p++ = h[i][0] / len;
      *p++ = h[i][1] / len;
    }
    n++;
  }
}

// --- End of code integrated from st.c ---

frame2freq_obj *frame2freq_construct_zero(const unsigned int frameSize,
                                          const unsigned int halfFrameSize) {
  frame2freq_obj *obj;

  obj = (frame2freq_obj *)malloc(sizeof(frame2freq_obj));
  obj->frameSize = frameSize;
  obj->halfFrameSize = halfFrameSize;

  obj->frame_float = (float *)malloc(sizeof(float) * frameSize);
  obj->st_result =
    (float *)malloc(sizeof(float) * halfFrameSize * frameSize * 2);

  set_wisfile();

  return obj;
}

void frame2freq_destroy(frame2freq_obj *obj) {
  free((void *)obj->frame_float);
  free((void *)obj->st_result);
  free((void *)obj);
}

void frame2freq_process(frame2freq_obj *obj, const frames_obj *frames,
                        freqs_obj *freqs) {
  unsigned int iSignal, iFreq, iTime;
  float sum_real, sum_imag;

  for (iSignal = 0; iSignal < frames->nSignals; iSignal++) {
    for (iTime = 0; iTime < obj->frameSize; iTime++) {
      obj->frame_float[iTime] = (float)frames->array[iSignal][iTime];
    }

    st(obj->frameSize, 0, obj->halfFrameSize - 1, obj->frame_float,
       obj->st_result);

    for (iFreq = 0; iFreq < obj->halfFrameSize; iFreq++) {
      sum_real = 0.0;
      sum_imag = 0.0;

      for (iTime = 0; iTime < obj->frameSize; iTime++) {
        unsigned int index = (iFreq * obj->frameSize + iTime) * 2;
        sum_real += obj->st_result[index];
        sum_imag += obj->st_result[index + 1];
      }

      // CORRECTED: Use interleaved indexing for the 2D float** array
      freqs->array[iSignal][2 * iFreq] = (float)(sum_real / obj->frameSize);
      freqs->array[iSignal][2 * iFreq + 1] =
        (float)(sum_imag / obj->frameSize);
    }
  }
}
