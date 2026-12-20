/*
 * extract_fits.c — Ultra-fast astronomical source extractor for 16-bit FITS glass plates.
 * Compile: clang -O3 -lm extract_fits.c -o extract_fits
 * Usage:   ./extract_fits <plate.fits> [snr_thresh=4.8] [min_npix=5]
 * Outputs CSV to stdout: x,y,peak_snr,flux,npix,fwhm_px,ell,sky,sig
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int cmp_float(const void *a, const void *b) {
    float fa = *(const float *)a, fb = *(const float *)b;
    return (fa > fb) - (fa < fb);
}

static inline uint16_t bswap16(uint16_t v) {
    return (uint16_t)((v >> 8) | (v << 8));
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <plate.fits> [snr_thresh] [min_npix]\n", argv[0]);
        return 1;
    }
    const char *path = argv[1];
    float snr_thresh = (argc >= 3) ? (float)atof(argv[2]) : 4.8f;
    int min_npix = (argc >= 4) ? atoi(argv[3]) : 5;

    FILE *fp = fopen(path, "rb");
    if (!fp) { perror("fopen"); return 1; }

    int nx = 0, ny = 0, bitpix = 16;
    double bzero = 0.0, bscale = 1.0;
    char blk[2880];
    int done = 0;
    while (!done && fread(blk, 1, 2880, fp) == 2880) {
        for (int i = 0; i < 2880; i += 80) {
            if (strncmp(blk + i, "END ", 4) == 0) { done = 1; break; }
            if (strncmp(blk + i, "NAXIS1  =", 9) == 0) nx = atoi(blk + i + 10);
            else if (strncmp(blk + i, "NAXIS2  =", 9) == 0) ny = atoi(blk + i + 10);
            else if (strncmp(blk + i, "BITPIX  =", 9) == 0) bitpix = atoi(blk + i + 10);
            else if (strncmp(blk + i, "BZERO   =", 9) == 0) bzero = atof(blk + i + 10);
            else if (strncmp(blk + i, "BSCALE  =", 9) == 0) bscale = atof(blk + i + 10);
        }
    }
    if (nx <= 0 || ny <= 0 || bitpix != 16) {
        fprintf(stderr, "Unsupported FITS: %dx%d BITPIX=%d\n", nx, ny, bitpix);
        fclose(fp);
        return 1;
    }

    size_t npix_tot = (size_t)nx * (size_t)ny;
    int16_t *raw = (int16_t *)malloc(npix_tot * sizeof(int16_t));
    if (!raw || fread(raw, sizeof(int16_t), npix_tot, fp) != npix_tot) {
        fprintf(stderr, "Read error\n");
        fclose(fp);
        return 1;
    }
    fclose(fp);

    float *img = (float *)malloc(npix_tot * sizeof(float));
    for (size_t i = 0; i < npix_tot; i++) {
        int16_t s = (int16_t)bswap16((uint16_t)raw[i]);
        img[i] = (float)(s * bscale + bzero);
    }
    free(raw);

    // 1. Local sky & robust MAD sigma on 64x64 grid
    const int CELL = 64;
    int gx = (nx + CELL - 1) / CELL;
    int gy = (ny + CELL - 1) / CELL;
    float *sky_g = (float *)malloc((size_t)gx * gy * sizeof(float));
    float *sig_g = (float *)malloc((size_t)gx * gy * sizeof(float));
    float *buf = (float *)malloc(CELL * CELL * sizeof(float));
    float *dev = (float *)malloc(CELL * CELL * sizeof(float));

    for (int cy = 0; cy < gy; cy++) {
        int y0 = cy * CELL, y1 = y0 + CELL; if (y1 > ny) y1 = ny;
        for (int cx = 0; cx < gx; cx++) {
            int x0 = cx * CELL, x1 = x0 + CELL; if (x1 > nx) x1 = nx;
            int k = 0;
            for (int y = y0; y < y1; y += 2)
                for (int x = x0; x < x1; x += 2)
                    buf[k++] = img[(size_t)y * nx + x];
            qsort(buf, k, sizeof(float), cmp_float);
            // Use 40th percentile to stay robust against star crowding & halos
            float med = buf[(int)(0.42 * k)];
            for (int i = 0; i < k; i++) dev[i] = fabsf(buf[i] - med);
            qsort(dev, k, sizeof(float), cmp_float);
            float sig = 1.4826f * dev[k / 2];
            if (sig < 50.0f) sig = 50.0f;
            sky_g[cy * gx + cx] = med;
            sig_g[cy * gx + cx] = sig;
        }
    }
    free(buf);
    free(dev);

    // 2. Background-subtracted image & light 3x3 Gaussian smooth
    float *sub = (float *)malloc(npix_tot * sizeof(float));
    float *sig_map = (float *)malloc(npix_tot * sizeof(float));
    for (int y = 0; y < ny; y++) {
        float fy = (y + 0.5f) / CELL - 0.5f;
        int y0 = (int)floorf(fy); if (y0 < 0) y0 = 0; if (y0 >= gy - 1) y0 = gy - 2; if (y0 < 0) y0 = 0;
        int y1 = (y0 + 1 < gy) ? y0 + 1 : y0;
        float ty = fy - y0; if (ty < 0) ty = 0; if (ty > 1) ty = 1;
        for (int x = 0; x < nx; x++) {
            float fx = (x + 0.5f) / CELL - 0.5f;
            int x0 = (int)floorf(fx); if (x0 < 0) x0 = 0; if (x0 >= gx - 1) x0 = gx - 2; if (x0 < 0) x0 = 0;
            int x1 = (x0 + 1 < gx) ? x0 + 1 : x0;
            float tx = fx - x0; if (tx < 0) tx = 0; if (tx > 1) tx = 1;
            float b00 = sky_g[y0*gx+x0], b10 = sky_g[y0*gx+x1], b01 = sky_g[y1*gx+x0], b11 = sky_g[y1*gx+x1];
            float s00 = sig_g[y0*gx+x0], s10 = sig_g[y0*gx+x1], s01 = sig_g[y1*gx+x0], s11 = sig_g[y1*gx+x1];
            float b = (1-ty)*((1-tx)*b00 + tx*b10) + ty*((1-tx)*b01 + tx*b11);
            float s = (1-ty)*((1-tx)*s00 + tx*s10) + ty*((1-tx)*s01 + tx*s11);
            sub[(size_t)y * nx + x] = img[(size_t)y * nx + x] - b;
            sig_map[(size_t)y * nx + x] = s;
        }
    }
    free(sky_g);
    free(sig_g);
    free(img);

    // Separable Gaussian matched filter (sigma = 2.0 px, 11x11 kernel) optimized for 5-10" glass-plate stars
    // Also keeps raw sub[] for sharp morphology & centroiding.
    const int KRAD = 5;
    const float KSIG = 2.0f;
    float kern[11];
    float ksum = 0.0f;
    for (int k = -KRAD; k <= KRAD; k++) {
        kern[k + KRAD] = expf(-0.5f * (float)(k * k) / (KSIG * KSIG));
        ksum += kern[k + KRAD];
    }
    for (int k = 0; k < 11; k++) kern[k] /= ksum;

    float *tmp = (float *)calloc(npix_tot, sizeof(float));
    float *sm = (float *)calloc(npix_tot, sizeof(float));
    for (int y = 0; y < ny; y++) {
        size_t ro = (size_t)y * nx;
        for (int x = KRAD; x < nx - KRAD; x++) {
            float acc = 0.0f;
            for (int k = -KRAD; k <= KRAD; k++) acc += kern[k + KRAD] * sub[ro + x + k];
            tmp[ro + x] = acc;
        }
    }
    for (int y = KRAD; y < ny - KRAD; y++) {
        for (int x = KRAD; x < nx - KRAD; x++) {
            float acc = 0.0f;
            for (int k = -KRAD; k <= KRAD; k++) acc += kern[k + KRAD] * tmp[(size_t)(y + k) * nx + x];
            sm[(size_t)y * nx + x] = acc;
        }
    }
    free(tmp);

    // Measure empirical ratio sigma_sm / sigma_raw across interior sample
    float *ratios = (float *)malloc(20000 * sizeof(float));
    int nr = 0;
    for (int y = 20; y < ny - 20 && nr < 20000; y += 13) {
        for (int x = 20; x < nx - 20 && nr < 20000; x += 13) {
            ratios[nr++] = fabsf(sm[(size_t)y * nx + x]) / sig_map[(size_t)y * nx + x];
        }
    }
    qsort(ratios, nr, sizeof(float), cmp_float);
    float sm_scale = 1.4826f * ratios[nr / 2];
    if (sm_scale < 0.15f) sm_scale = 0.15f;
    free(ratios);

    // 3. Peak finding + connected-component morphology (BFS within +/-10 px)
    uint8_t *vis = (uint8_t *)calloc(npix_tot, 1);
    int qx[1024], qy[1024];

    printf("x,y,peak_snr,flux,npix,fwhm_px,ell,sky_sig\n");
    const int MARGIN = 12;
    for (int y = MARGIN; y < ny - MARGIN; y++) {
        for (int x = MARGIN; x < nx - MARGIN; x++) {
            size_t idx = (size_t)y * nx + x;
            float s_eff = sig_map[idx] * sm_scale;
            float val = sm[idx];
            if (val < snr_thresh * s_eff) continue;
            // Must be strict local max in 7x7 neighborhood
            int is_max = 1;
            for (int dy = -3; dy <= 3 && is_max; dy++) {
                for (int dx = -3; dx <= 3; dx++) {
                    if (dx == 0 && dy == 0) continue;
                    float nb = sm[(size_t)(y + dy) * nx + (x + dx)];
                    if (nb > val || (nb == val && (dy < 0 || (dy == 0 && dx < 0)))) {
                        is_max = 0; break;
                    }
                }
            }
            if (!is_max) continue;

            // Flood-fill connected component > 2.5 * s_eff within 12 px radius
            float cut = 2.5f * s_eff;
            int head = 0, tail = 0;
            qx[tail] = x; qy[tail] = y; tail++;
            vis[idx] = 1;
            double sum_w = 0, sum_x = 0, sum_y = 0;
            int np = 0;
            int xs[1024], ys[1024];
            float ws[1024];

            while (head < tail && np < 1024) {
                int cx = qx[head], cy = qy[head]; head++;
                size_t ci = (size_t)cy * nx + cx;
                float w = sub[ci];
                if (w < 0) w = 0;
                xs[np] = cx; ys[np] = cy; ws[np] = w; np++;
                sum_w += w; sum_x += w * cx; sum_y += w * cy;

                const int dxs[4] = {-1, 1, 0, 0};
                const int dys[4] = {0, 0, -1, 1};
                for (int d = 0; d < 4; d++) {
                    int nx2 = cx + dxs[d], ny2 = cy + dys[d];
                    if (nx2 < 2 || nx2 >= nx - 2 || ny2 < 2 || ny2 >= ny - 2) continue;
                    if (abs(nx2 - x) > 12 || abs(ny2 - y) > 12) continue;
                    size_t ni = (size_t)ny2 * nx + nx2;
                    if (!vis[ni] && sm[ni] >= cut && tail < 1024) {
                        vis[ni] = 1;
                        qx[tail] = nx2; qy[tail] = ny2; tail++;
                    }
                }
            }
            // Clear visited markers for reuse
            for (int i = 0; i < np; i++) vis[(size_t)ys[i] * nx + xs[i]] = 0;

            if (np < min_npix || sum_w <= 0) continue;
            double mx = sum_x / sum_w, my = sum_y / sum_w;
            double mxx = 0, myy = 0, mxy = 0;
            for (int i = 0; i < np; i++) {
                double dx = xs[i] - mx, dy = ys[i] - my, w = ws[i];
                mxx += w * dx * dx;
                myy += w * dy * dy;
                mxy += w * dx * dy;
            }
            mxx /= sum_w; myy /= sum_w; mxy /= sum_w;
            // Add pixel variance 1/12
            mxx += 0.0833; myy += 0.0833;
            double tr = mxx + myy;
            double det_m = mxx * myy - mxy * mxy;
            double disc = tr * tr - 4.0 * det_m;
            if (disc < 0) disc = 0;
            double lam1 = 0.5 * (tr + sqrt(disc));
            double lam2 = 0.5 * (tr - sqrt(disc));
            if (lam2 < 0.01) lam2 = 0.01;
            double a_ax = sqrt(lam1), b_ax = sqrt(lam2);
            double ell = (a_ax > 0) ? (1.0 - b_ax / a_ax) : 0.0;
            double fwhm = 2.3548 * sqrt(0.5 * (lam1 + lam2));

            printf("%.2f,%.2f,%.2f,%.1f,%d,%.2f,%.3f,%.1f\n",
                   mx, my, val / s_eff, sum_w, np, fwhm, ell, s_eff);
        }
    }

    free(vis);
    free(sm);
    free(sub);
    free(sig_map);
    return 0;
}
