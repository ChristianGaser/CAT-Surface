/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Runs the networks of a CAT_Net with ONNX Runtime (https://onnxruntime.ai)
 * on the CPU.  The library is opened at run time and is no dependency of
 * libCAT: what uses no network runs without it.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_NET_ONNX_H_
#define _CAT_NET_ONNX_H_

#include "CAT_Net.h"

#ifdef __cplusplus
extern "C"
{
#endif

    /** An open ONNX Runtime and the folder of its models. */
    typedef struct CAT_NetOnnx CAT_NetOnnx;

    /**
     * \brief Open ONNX Runtime, version 1.17 or newer.
     *
     * Without a name the library is the one the environment variable
     * CAT_ONNXRUNTIME names, else the one in the folder of the program, else
     * one the system finds.
     *
     * \param library   (in)  file name of the shared library, or NULL
     * \param model_dir (in)  folder of the models, <name>.onnx, as T1Prep's
     *                        "python -m t1prep.nn.onnx_graph" writes them
     * \param n_threads (in)  threads per network; <= 0: the default of libCAT.
     *                        The result does not depend on it.
     * \param net       (out) runs the networks; net->ctx is the return value
     * \return the open library, or NULL with a message on stderr
     */
    CAT_NetOnnx *CAT_NetOnnxOpen(const char *library, const char *model_dir, int n_threads,
                                 CAT_Net *net);

    /**
     * \brief Release what CAT_NetOnnxOpen() returned.
     *
     * The library stays loaded until the process ends.
     *
     * \param o (in) the return value of CAT_NetOnnxOpen(), or NULL
     */
    void CAT_NetOnnxClose(CAT_NetOnnx *o);

#ifdef __cplusplus
}
#endif

#endif
