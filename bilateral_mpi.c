/*
 * Filtro bilateral PARALELO com MPI e Intel PCM.
 * Base: bilateral_omp.c (mesmo kernel, etapas e API PCM).
 * Tomasi & Manduchi, ICCV 1998, DOI 10.1109/ICCV.1998.710815.
 *
 * Windows (MSYS2 MinGW64/UCRT64):
 *   gcc -O3 -o bilateral_mpi.exe bilateral_mpi.c -lmsmpi -lm
 * Linux (sem PCM nesta integracao):
 *   mpicc -O3 -o bilateral_mpi bilateral_mpi.c -lm
 *
 * Uso: mpiexec -n P bilateral_mpi.exe [raio] [imagem.ppm|pgm] [sigma_ruido] [--save] [--validar]
 *      mpiexec -n P bilateral_mpi.exe [raio] --sintetica W H [sigma_ruido] [--save] [--validar]
 *
 * PCM: somente rank 0 acessa os contadores. As medicoes de energia
 * referem-se aos dominios de hardware expostos pela DLL, nao a cada processo.
 * Comparacao de energia: executar todos os processos na mesma maquina.
 * A etapa do filtro inclui comunicacao, alocacoes locais e sincronizacao.
 */
#include "bilateral_common.h"
#include "bilateral_common.c"

#include <mpi.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <windows.h>

typedef int (__cdecl *pcm_init_fn)(void);
typedef int (__cdecl *pcm_measure_start_fn)(void);
typedef double (__cdecl *pcm_measure_stop_fn)(void);
typedef void (__cdecl *pcm_cleanup_fn)(void);

typedef struct {
    HMODULE dll;
    pcm_init_fn init;
    pcm_measure_start_fn measure_start;
    pcm_measure_stop_fn measure_stop;
    pcm_cleanup_fn cleanup;
    int active;
} PcmApi;

static int pcm_load(PcmApi *api) {
    memset(api, 0, sizeof(*api));

    /* Deixe pcm_energy.dll na mesma pasta do bilateral_mpi.exe. */
    api->dll = LoadLibraryA("pcm_energy.dll");
    if (!api->dll) {
        fprintf(stderr, "Aviso: nao foi possivel carregar pcm_energy.dll (erro %lu).\n",
                (unsigned long)GetLastError());
        return 0;
    }

    api->init = (pcm_init_fn)GetProcAddress(api->dll, "pcm_init");
    api->measure_start = (pcm_measure_start_fn)GetProcAddress(api->dll, "pcm_measure_start");
    api->measure_stop = (pcm_measure_stop_fn)GetProcAddress(api->dll, "pcm_measure_stop");
    api->cleanup = (pcm_cleanup_fn)GetProcAddress(api->dll, "pcm_cleanup");

    if (!api->init || !api->measure_start || !api->measure_stop || !api->cleanup) {
        fprintf(stderr, "Aviso: a DLL nao exporta todas as funcoes esperadas.\n");
        FreeLibrary(api->dll);
        memset(api, 0, sizeof(*api));
        return 0;
    }

    const int status = api->init();
    if (status != 0) {
        fprintf(stderr, "Aviso: Intel PCM nao inicializado (codigo %d).\n", status);
        FreeLibrary(api->dll);
        memset(api, 0, sizeof(*api));
        return 0;
    }

    api->active = 1;
    fprintf(stderr, "Intel PCM inicializado com sucesso.\n");
    return 1;
}

static int pcm_measure_begin(PcmApi *api) {
    return (api->active && api->measure_start() == 0);
}

static double pcm_measure_end(PcmApi *api) {
    if (!api->active) return -1.0;
    return api->measure_stop();
}

static void pcm_unload(PcmApi *api) {
    if (api->active) api->cleanup();
    if (api->dll) FreeLibrary(api->dll);
    memset(api, 0, sizeof(*api));
}
#else
typedef struct { int active; } PcmApi;

static int pcm_load(PcmApi *api) {
    memset(api, 0, sizeof(*api));
    fprintf(stderr, "Aviso: medicao Intel PCM disponivel somente no Windows nesta integracao.\n");
    return 0;
}

static int pcm_measure_begin(PcmApi *api) { (void)api; return 0; }
static double pcm_measure_end(PcmApi *api) { (void)api; return -1.0; }
static void pcm_unload(PcmApi *api) { (void)api; }
#endif

static void print_measurement(const char *label, double seconds, double joules) {
    fprintf(stderr, "%-22s tempo: %.6f s  |  energia: ", label, seconds);
    if (joules >= 0.0) {
        fprintf(stderr, "%.6f J\n", joules);
    } else {
        fprintf(stderr, "indisponivel\n");
    }
}

/* Referencia sequencial (so para --validar). */
static void filtro_sequencial(const Image *src, Image *dst, int radius, float sigma_s, float sigma_r) {
    const int w = src->width, h = src->height, ch = src->channels;
    const size_t n = (size_t)w * (size_t)h;
    const float inv_2r2 = 1.0f / (2.0f * sigma_r * sigma_r);
    int k = 0;
    float *spatial = make_spatial_kernel(radius, sigma_s, &k);
    for (int c = 0; c < ch; c++) {
        const float *in = src->data + (size_t)c * n;
        float *out = dst->data + (size_t)c * n;
        for (int y = 0; y < h; y++)
            for (int x = 0; x < w; x++)
                out[(size_t)y * w + x] = bilateral_pixel(in, w, h, x, y, radius, k, spatial, inv_2r2);
    }
    free(spatial);
}

/* Divisao estatica de linhas, equivalente ao schedule(static) do OpenMP. */
static void faixa(int h, int np, int p, int *r0, int *r1) {
    const int base = h / np, rem = h % np;
    *r0 = p * base + (p < rem ? p : rem);
    *r1 = *r0 + base + (p < rem ? 1 : 0);
}

static void *mpi_alloc(size_t count, size_t size, int rank) {
    if (count == 0) count = 1;
    void *ptr = count <= SIZE_MAX / size ? malloc(count * size) : NULL;
    if (!ptr) {
        fprintf(stderr, "[%d] Falha de alocacao MPI.\n", rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
        exit(1);
    }
    return ptr;
}

/* Todos os ranks executam esta funcao. Apenas rank 0 possui src e dst completos.
 * O Scatterv recebe um buffer empacotado sem sobreposicao: halos de faixas
 * adjacentes podem conter os mesmos pixels, mas ocupam posicoes diferentes
 * nesse buffer. Isso evita leituras sobrepostas no buffer de envio do Scatterv.
 */
static void bilateral_filter_mpi(const Image *src, Image *dst, int radius,
                                 float sigma_s, float sigma_r, int rank, int np,
                                 double *t_calc_local) {
    int dims[3] = {0, 0, 0};
    if (rank == 0) {
        dims[0] = src->width;
        dims[1] = src->height;
        dims[2] = src->channels;
    }
    /* Os demais ranks aguardam aqui ate rank 0 iniciar a medicao. */
    MPI_Bcast(dims, 3, MPI_INT, 0, MPI_COMM_WORLD);
    const int w = dims[0], h = dims[1], ch = dims[2];
    if (w <= 0 || h <= 0 || (size_t)w * (size_t)h > INT_MAX) {
        if (rank == 0) fprintf(stderr, "Imagem excede o limite de contagem do MPI.\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
        exit(1);
    }
    const size_t n = (size_t)w * (size_t)h;
    const float inv_2r2 = 1.0f / (2.0f * sigma_r * sigma_r);

    int *scount = mpi_alloc(np, sizeof(int), rank);
    int *sdisp  = mpi_alloc(np, sizeof(int), rank);
    int *gcount = mpi_alloc(np, sizeof(int), rank);
    int *gdisp  = mpi_alloc(np, sizeof(int), rank);
    int *origem = mpi_alloc(np, sizeof(int), rank);
    size_t packed_n = 0;
    int my_r0 = 0, my_r1 = 0, my_lo = 0, my_hi = 0;

    for (int p = 0; p < np; p++) {
        int r0, r1;
        faixa(h, np, p, &r0, &r1);
        int lo = radius > r0 ? 0 : r0 - radius;
        int hi = radius > h - r1 ? h : r1 + radius;
        if (r0 == r1) lo = hi = r0; /* rank sem linhas */
        scount[p] = (hi - lo) * w;
        origem[p] = lo * w;
        if ((size_t)scount[p] > (size_t)INT_MAX - packed_n) {
            if (rank == 0) fprintf(stderr, "Buffer de halos excede o limite de Scatterv.\n");
            MPI_Abort(MPI_COMM_WORLD, 1);
            exit(1);
        }
        sdisp[p] = (int)packed_n;
        packed_n += (size_t)scount[p];
        gcount[p] = (r1 - r0) * w;
        gdisp[p] = r0 * w;
        if (p == rank) { my_r0 = r0; my_r1 = r1; my_lo = lo; my_hi = hi; }
    }

    float *local_in = mpi_alloc(scount[rank], sizeof(float), rank);
    float *local_out = mpi_alloc(gcount[rank], sizeof(float), rank);
    float *packed = rank == 0 ? mpi_alloc(packed_n, sizeof(float), rank) : NULL;
    const int hh = my_hi - my_lo;
    int k = 0;
    float *spatial = make_spatial_kernel(radius, sigma_s, &k);
    *t_calc_local = 0.0;

    for (int c = 0; c < ch; c++) {
        if (rank == 0) {
            const float *in = src->data + (size_t)c * n;
            for (int p = 0; p < np; p++) {
                if (scount[p] > 0)
                    memcpy(packed + sdisp[p], in + origem[p],
                           (size_t)scount[p] * sizeof(float));
            }
        }
        /* Envia a cada processo sua faixa de linhas mais os halos. */
        MPI_Scatterv(packed, scount, sdisp, MPI_FLOAT,
                     local_in, scount[rank], MPI_FLOAT, 0, MPI_COMM_WORLD);

        /* Mesmo laco e bilateral_pixel da versao OpenMP, em coordenadas locais. */
        const double tc0 = MPI_Wtime();
        for (int y = my_r0; y < my_r1; y++) {
            for (int x = 0; x < w; x++) {
                local_out[(size_t)(y - my_r0) * w + x] =
                    bilateral_pixel(local_in, w, hh, x, y - my_lo,
                                    radius, k, spatial, inv_2r2);
            }
        }
        *t_calc_local += MPI_Wtime() - tc0;

        /* Recolhe apenas as linhas calculadas, sem halos. */
        MPI_Gatherv(local_out, gcount[rank], MPI_FLOAT,
                    rank == 0 ? dst->data + (size_t)c * n : NULL,
                    gcount, gdisp, MPI_FLOAT, 0, MPI_COMM_WORLD);
    }
    free(spatial);
    free(packed);
    free(local_in);
    free(local_out);
    free(origem);
    free(scount);
    free(sdisp);
    free(gcount);
    free(gdisp);
}

static void usage(const char *argv0) {
    fprintf(stderr, "Uso:\n");
    fprintf(stderr, "  mpiexec -n P %s [raio] [imagem.ppm|pgm] [sigma_ruido] [--save] [--validar]\n", argv0);
    fprintf(stderr, "  mpiexec -n P %s [raio] --sintetica W H [sigma_ruido] [--save] [--validar]\n", argv0);
}

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int rank = 0, np = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &np);

    /* Argumentos da versao OpenMP, sem nthreads (vem de mpiexec -n P). */
    int radius = 9, synth_w = 0, synth_h = 0;
    const char *image_path = DEFAULT_IMAGE;
    int do_save = 0, validar = 0, argi = 1, args_ok = 1;
    float noise_sigma = 25.0f;

    if (argi < argc && is_number(argv[argi])) radius = atoi(argv[argi++]);
    if (argi < argc && strncmp(argv[argi], "--", 2) != 0) {
        image_path = argv[argi++];
    } else if (argi < argc && strcmp(argv[argi], "--sintetica") == 0) {
        if (argc < argi + 3) args_ok = 0;
        else {
            synth_w = atoi(argv[argi + 1]);
            synth_h = atoi(argv[argi + 2]);
            image_path = NULL;
            argi += 3;
        }
    }
    if (argi < argc && is_number(argv[argi])) noise_sigma = (float)atof(argv[argi++]);
    for (; argi < argc; argi++) {
        if (strcmp(argv[argi], "--save") == 0) do_save = 1;
        else if (strcmp(argv[argi], "--validar") == 0) validar = 1;
        else args_ok = 0;
    }
    if (!args_ok || radius < 1 || (image_path == NULL && (synth_w < 16 || synth_h < 16))) {
        if (rank == 0) usage(argv[0]);
        MPI_Finalize();
        return 1;
    }

    const float sigma_s = (float)radius / 2.0f;
    const float sigma_r = (noise_sigma > 0.0f) ? (2.0f * noise_sigma) : 30.0f;
    PcmApi pcm = {0};
    Image src = {0}, original = {0}, out = {0};
    double elapsed_entrada = 0.0, elapsed_gaussian = 0.0, elapsed_filter = 0.0;
    double energy_entrada = -1.0, energy_gaussian = -1.0, energy_filter = -1.0;
    double elapsed_psnr = 0.0, energy_psnr = -1.0;
    int filter_measure_started = 0;
    double t0_filter = 0.0;

    if (rank == 0) {
        /* Inicializacao do PCM fora dos intervalos medidos. */
        pcm_load(&pcm);

        /* ETAPA 1: leitura/geracao da imagem de entrada. */
        const int entrada_measure_started = pcm_measure_begin(&pcm);
        const double t0_entrada = wall_time();
        if (image_path) src = load_pnm(image_path);
        else {
            src = image_alloc(synth_w, synth_h, 1);
            generate_synthetic_image(&src);
        }
        original = image_clone(&src);
        elapsed_entrada = wall_time() - t0_entrada;
        energy_entrada = entrada_measure_started ? pcm_measure_end(&pcm) : -1.0;

        /* ETAPA 2: aplicacao do ruido gaussiano (mesma semente do OpenMP). */
        const int gaussian_measure_started = pcm_measure_begin(&pcm);
        const double t0_gaussian = wall_time();
        add_gaussian_noise(&src, noise_sigma, 20260920u);
        elapsed_gaussian = wall_time() - t0_gaussian;
        energy_gaussian = gaussian_measure_started ? pcm_measure_end(&pcm) : -1.0;

        fprintf(stderr, "bilateral MPI  |  %dx%d x %d  |  raio %d  |  processos=%d\n",
                src.width, src.height, src.channels, radius, np);
        fprintf(stderr, "entrada: %s  |  sigma_s=%.2f sigma_r=%.2f AWGN=%.1f\n",
                image_path ? image_path : "(sintetica)", sigma_s, sigma_r, noise_sigma);
        out = image_alloc(src.width, src.height, src.channels);
    }

    /* ETAPA 3: todos prontos; somente rank 0 mede tempo e energia.
     * O Bcast dentro do filtro libera os workers depois do inicio da medicao. */
    MPI_Barrier(MPI_COMM_WORLD);
    if (rank == 0) {
        filter_measure_started = pcm_measure_begin(&pcm);
        t0_filter = wall_time();
    }
    double t_calc_local = 0.0;
    bilateral_filter_mpi(&src, &out, radius, sigma_s, sigma_r, rank, np, &t_calc_local);
    MPI_Barrier(MPI_COMM_WORLD);
    if (rank == 0) {
        elapsed_filter = wall_time() - t0_filter;
        energy_filter = filter_measure_started ? pcm_measure_end(&pcm) : -1.0;
    }
    /* Diagnostico adicional do MPI, fora da regiao medida. */
    MPI_Barrier(MPI_COMM_WORLD);
    double t_calc_max = 0.0, t_calc_min = 0.0;
    MPI_Reduce(&t_calc_local, &t_calc_max, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&t_calc_local, &t_calc_min, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD);

    int ok_validacao = 1;
    if (rank == 0) {
        /* ETAPA 4: calculo dos dois valores de PSNR, igual ao OpenMP. */
        const int psnr_measure_started = pcm_measure_begin(&pcm);
        const double t0_psnr = wall_time();
        const double psnr_original_out = psnr(&original, &out);
        const double psnr_original_src = psnr(&original, &src);
        elapsed_psnr = wall_time() - t0_psnr;
        energy_psnr = psnr_measure_started ? pcm_measure_end(&pcm) : -1.0;
        fprintf(stderr, "PSNR bilateral vs original = %.2f dB\n", psnr_original_out);
        fprintf(stderr, "PSNR gaussian vs original = %.2f dB\n", psnr_original_src);

        /* Salvamento e validacao ficam fora dos intervalos medidos. */
        if (do_save) {
            ensure_out_dir();
            char path[256];
            path_join(path, sizeof(path), "saida_mpi.ppm");
            save_pnm(path, &out);
            fprintf(stderr, "gravado: %s\n", path);
        }
        if (validar) {
            Image ref = image_alloc(src.width, src.height, src.channels);
            filtro_sequencial(&src, &ref, radius, sigma_s, sigma_r);
            const double err = max_abs_diff(&ref, &out);
            ok_validacao = err < 1e-6;
            fprintf(stderr, "Validacao (MPI vs sequencial): erro maximo = %.6e -> %s\n",
                    err, ok_validacao ? "OK" : "FALHOU");
            image_free(&ref);
        }

        fprintf(stderr, "\n========== TEMPO E ENERGIA (INTEL PCM) ==========\n");
        print_measurement("Entrada:", elapsed_entrada, energy_entrada);
        print_measurement("Filtro gaussiano:", elapsed_gaussian, energy_gaussian);
        print_measurement("Filtro bilateral:", elapsed_filter, energy_filter);
        print_measurement("Calculo do PSNR:", elapsed_psnr, energy_psnr);
        const double energy_total =
            (energy_entrada >= 0.0 && energy_gaussian >= 0.0 &&
             energy_filter >= 0.0 && energy_psnr >= 0.0)
            ? energy_entrada + energy_gaussian + energy_filter + energy_psnr : -1.0;
        print_measurement("Totais: ", elapsed_entrada + elapsed_gaussian + elapsed_filter + elapsed_psnr,
                          energy_total);
        fprintf(stderr, "=================================================\n");
        fprintf(stderr, "  calculo (max proc.): tempo: %.6f s\n", t_calc_max);
        fprintf(stderr, "  comunicacao+espera:  tempo: %.6f s\n", elapsed_filter - t_calc_max);
        fprintf(stderr, "  calculo min/max proc.: %.6f / %.6f s  (desequilibrio %.1f%%)\n",
                t_calc_min, t_calc_max,
                t_calc_max > 0.0 ? 100.0 * (t_calc_max - t_calc_min) / t_calc_max : 0.0);
        /* Tempo do filtro para scripts que esperam uma linha parseavel. */
        printf("tempo_s=%.6f\n", elapsed_filter);
        fflush(stdout);
        image_free(&src);
        image_free(&original);
        image_free(&out);
        pcm_unload(&pcm);
    }
    /* Todos os ranks retornam o mesmo codigo de validacao. */
    MPI_Bcast(&ok_validacao, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Finalize();
    return ok_validacao ? 0 : 1;
}
