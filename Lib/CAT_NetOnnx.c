/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Networks through ONNX Runtime, opened at run time.  See CAT_NetOnnx.h.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32) || defined(_WIN64)
#include <windows.h>
#include <specstrings.h>
#ifndef _Frees_ptr_opt_ /* an annotation of ONNX Runtime's header MinGW lacks */
#define _Frees_ptr_opt_
#endif
#else
#include <dlfcn.h>
#include <unistd.h>
#endif

#include "CAT_NetOnnx.h"
#include "CAT_NiftiLib.h"
#include "CAT_Vol.h"
#include "onnxruntime_c_api.h"

struct CAT_NetOnnx
{
    const OrtApi *api;
    OrtEnv *env;
    OrtSessionOptions *options;
    OrtMemoryInfo *memory;
    char *model_dir;
};

typedef const OrtApiBase *(ORT_API_CALL *get_api_base_fn)(void);

/* =========================================================================
 * The library
 * ========================================================================= */

/* The function OrtGetApiBase() of the shared library file, or NULL.  With
   say the reason is printed. */
static get_api_base_fn
load_library(const char *file, int say)
{
    /* the standard has no conversion from an object to a function pointer */
    union
    {
        void *object;
        get_api_base_fn function;
    } entry;

#if defined(_WIN32) || defined(_WIN64)
    HMODULE lib = LoadLibraryA(file);

    entry.function = lib ? (get_api_base_fn)(void *)GetProcAddress(lib, "OrtGetApiBase") : NULL;
    if (!entry.function && say)
        fprintf(stderr, "Error: %s could not be loaded (Windows error %lu).\n", file,
                (unsigned long)GetLastError());
#else
    void *lib = dlopen(file, RTLD_NOW | RTLD_LOCAL);

    entry.object = lib ? dlsym(lib, "OrtGetApiBase") : NULL;
    if (!entry.object && say)
        fprintf(stderr, "Error: %s could not be loaded: %s\n", file, dlerror());
#endif
    return entry.function;
}

/* OrtGetApiBase() of the library in the folder of the program, or NULL. */
static get_api_base_fn
load_beside_program(void)
{
#if defined(__APPLE__)
    return load_library("@executable_path/libonnxruntime.dylib", 0);
#elif defined(__linux__)
    char file[4096];
    const ssize_t n = readlink("/proc/self/exe", file, sizeof(file) - 32);
    char *slash;

    if (n <= 0)
        return NULL;
    file[n] = '\0';
    slash = strrchr(file, '/');
    if (!slash)
        return NULL;
    strcpy(slash + 1, "libonnxruntime.so");
    return load_library(file, 0);
#else
    return NULL; /* Windows looks there first itself */
#endif
}

/* The API of the library, or NULL with a message. */
static const OrtApi *
open_api(const char *library)
{
#if defined(_WIN32) || defined(_WIN64)
    static const char *const names[] = {"onnxruntime.dll"};
#elif defined(__APPLE__)
    static const char *const names[] = {"libonnxruntime.dylib"};
#else
    static const char *const names[] = {"libonnxruntime.so.1", "libonnxruntime.so"};
#endif
    const char *env = getenv("CAT_ONNXRUNTIME");
    const OrtApiBase *base;
    const OrtApi *api;
    get_api_base_fn get = NULL;
    size_t i;

    if (!library && env && *env)
        library = env;
    if (library)
    {
        get = load_library(library, 1);
        if (!get)
            return NULL;
    }
    else
        get = load_beside_program();
    for (i = 0; !get && i < sizeof(names) / sizeof(names[0]); i++)
        get = load_library(names[i], 0);
    if (!get)
    {
        fprintf(stderr,
                "Error: ONNX Runtime was not found.  Put its shared library (%s, from\n"
                "https://github.com/microsoft/onnxruntime/releases) into the folder of this\n"
                "program, or name it in the environment variable CAT_ONNXRUNTIME.\n",
                names[sizeof(names) / sizeof(names[0]) - 1]);
        return NULL;
    }
    base = get();
    api = base ? base->GetApi(ORT_API_VERSION) : NULL;
    if (!api) /* Windows brings an old one of its own */
        fprintf(stderr, "Error: ONNX Runtime %s is too old; 1.%d or newer is needed.\n",
                base ? base->GetVersionString() : "?", ORT_API_VERSION);
    return api;
}

/* Prints what a call returned and releases it; 0 if it succeeded. */
static int
failed(const OrtApi *api, OrtStatus *status, const char *what)
{
    if (!status)
        return 0;
    fprintf(stderr, "Error: ONNX Runtime, %s: %s\n", what, api->GetErrorMessage(status));
    api->ReleaseStatus(status);
    return 1;
}

/* =========================================================================
 * Running a network
 * ========================================================================= */

/* The content of <dir>/<name>.onnx (free() it) and its size, or NULL with a
   message. */
static void *
read_model(const char *dir, const char *name, size_t *size)
{
    const size_t room = strlen(dir) + strlen(name) + 8;
    char *file = (char *)malloc(room);
    void *data = NULL;
    FILE *fp;
    long n;

    if (!file)
        return NULL;
    snprintf(file, room, "%s/%s.onnx", dir, name);
    fp = fopen(file, "rb");
    if (fp && !fseek(fp, 0, SEEK_END) && (n = ftell(fp)) > 0 && !fseek(fp, 0, SEEK_SET))
    {
        *size = (size_t)n;
        data = malloc(*size);
        if (data && fread(data, 1, *size, fp) != *size)
        {
            free(data);
            data = NULL;
        }
    }
    if (fp)
        fclose(fp);
    if (!data)
        fprintf(stderr, "Error: the network %s could not be read.\n", file);
    free(file);
    return data;
}

/* Copies the output of a network to out if it has the expected dimensions and
   is in single precision: the data comes as it is stored, unconverted. */
static int
copy_output(const OrtApi *api, OrtValue *value, const char *name, const int odims[4], float *out)
{
    const int64_t want[5] = {1, odims[0], odims[1], odims[2], odims[3]};
    int64_t dims[5] = {0, 0, 0, 0, 0};
    ONNXTensorElementDataType type = ONNX_TENSOR_ELEMENT_DATA_TYPE_UNDEFINED;
    OrtTensorTypeAndShapeInfo *info = NULL;
    float *data = NULL;
    size_t rank = 0;
    int bad;

    if (failed(api, api->GetTensorTypeAndShape(value, &info), name))
        return 1;
    bad = failed(api, api->GetTensorElementType(info, &type), name) ||
          failed(api, api->GetDimensionsCount(info, &rank), name);
    if (!bad && rank == 5)
        bad = failed(api, api->GetDimensions(info, dims, 5), name);
    if (!bad)
    {
        ONNXTensorElementDataType type = ONNX_TENSOR_ELEMENT_DATA_TYPE_UNDEFINED;

        bad = failed(api, api->GetTensorElementType(info, &type), name);
        if (!bad && type != ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT)
        {
            fprintf(stderr, "Error: the output of the network %s is not a float tensor.\n", name);
            bad = 1;
        }
    }
    api->ReleaseTensorTypeAndShapeInfo(info);
    if (bad)
        return 1;
    if (memcmp(dims, want, sizeof(want)))
    {
        fprintf(stderr, "Error: the output of the network %s has other dimensions than expected.\n",
                name);
        return 1;
    }
    if (type != ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT)
    {
        fprintf(stderr, "Error: the output of the network %s is not in single precision.\n", name);
        return 1;
    }
    if (failed(api, api->GetTensorMutableData(value, (void **)&data), name))
        return 1;
    memcpy(out, data, sizeof(float) * (size_t)odims[0] * odims[1] * odims[2] * odims[3]);
    return 0;
}

/* CAT_Net::run().  Every call has a session of its own: making one takes some
   hundredths of a second, and a kept one holds on to its memory. */
static int
run(void *ctx, const char *name, const int idims[4], const float *in, const int odims[4],
    float *out)
{
    static const char *const input[1] = {"x"}, *const output[1] = {"y"};
    const CAT_NetOnnx *o = (const CAT_NetOnnx *)ctx;
    const OrtApi *api = o->api;
    const int64_t dims[5] = {1, idims[0], idims[1], idims[2], idims[3]};
    const size_t bytes = sizeof(float) * (size_t)idims[0] * idims[1] * idims[2] * idims[3];
    OrtSession *session = NULL;
    OrtValue *x = NULL, *y = NULL;
    size_t size = 0;
    void *model = read_model(o->model_dir, name, &size);
    int bad;

    if (!model)
        return 1;
    bad = failed(api, api->CreateSessionFromArray(o->env, model, size, o->options, &session), name);
    free(model);
    if (!bad) /* the input is only read, but the API has no const for that */
        bad = failed(api, api->CreateTensorWithDataAsOrtValue(o->memory, (void *)in, bytes, dims, 5,
                                                              ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT,
                                                              &x), name);
    if (!bad)
        bad = failed(api, api->Run(session, NULL, input, (const OrtValue *const *)&x, 1, output, 1,
                                   &y), name);
    if (!bad)
        bad = copy_output(api, y, name, odims, out);
    if (y)
        api->ReleaseValue(y);
    if (x)
        api->ReleaseValue(x);
    if (session)
        api->ReleaseSession(session);
    return bad;
}

/**
 * \brief Open ONNX Runtime, version 1.17 or newer.
 *
 * See CAT_NetOnnx.h.
 *
 * \param library   (in)  file name of the shared library, or NULL
 * \param model_dir (in)  folder of the models, <name>.onnx
 * \param n_threads (in)  threads per network; <= 0: the default of libCAT
 * \param net       (out) runs the networks; net->ctx is the return value
 * \return the open library, or NULL with a message on stderr
 */
CAT_NetOnnx *
CAT_NetOnnxOpen(const char *library, const char *model_dir, int n_threads, CAT_Net *net)
{
    CAT_NetOnnx *o = (CAT_NetOnnx *)calloc(1, sizeof(*o));
    const size_t room = strlen(model_dir) + 1;
    const OrtApi *api;

    if (o)
        o->model_dir = (char *)malloc(room);
    if (!o || !o->model_dir)
    {
        fprintf(stderr, "Error: out of memory.\n");
        free(o);
        return NULL;
    }
    memcpy(o->model_dir, model_dir, room);
    o->api = api = open_api(library);
    if (n_threads <= 0)
        n_threads = cat_parallel_nthreads(1 << 20);
    /* No arena: it would keep the peak of a network for no use.  The number of
       threads is always set: the default of ONNX Runtime is every core of the
       machine, whatever a cluster job may use. */
    if (!api || failed(api, api->CreateEnv(ORT_LOGGING_LEVEL_ERROR, "CAT", &o->env), "start") ||
        failed(api, api->DisableTelemetryEvents(o->env), "start") ||
        failed(api, api->CreateSessionOptions(&o->options), "options") ||
        failed(api, api->SetIntraOpNumThreads(o->options, n_threads), "threads") ||
        failed(api, api->DisableCpuMemArena(o->options), "options") ||
        failed(api, api->CreateCpuMemoryInfo(OrtArenaAllocator, OrtMemTypeDefault, &o->memory),
               "memory"))
    {
        CAT_NetOnnxClose(o);
        return NULL;
    }
    net->run = run;
    net->ctx = o;
    return o;
}

/**
 * \brief Release what CAT_NetOnnxOpen() returned.
 *
 * \param o (in) the return value of CAT_NetOnnxOpen(), or NULL
 */
void
CAT_NetOnnxClose(CAT_NetOnnx *o)
{
    if (!o)
        return;
    if (o->memory)
        o->api->ReleaseMemoryInfo(o->memory);
    if (o->options)
        o->api->ReleaseSessionOptions(o->options);
    if (o->env)
        o->api->ReleaseEnv(o->env);
    free(o->model_dir);
    free(o);
}
