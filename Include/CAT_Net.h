/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * How libCAT runs a neural network: through a function of the caller.
 *
 * libCAT holds what happens around the networks (CAT_BrainNet) and leaves the
 * networks to whoever calls it: the CAT_* tools run them with ONNX Runtime
 * (CAT_NetOnnx), a browser can run them with ONNX Runtime Web, Python with
 * what it has.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_NET_H_
#define _CAT_NET_H_

#ifdef __cplusplus
extern "C"
{
#endif

    /**
     * \brief What runs the networks.
     *
     * run() evaluates the network called name (its file name in T1Prep
     * without the extension, such as "brain_extraction_model").  A tensor
     * has four dimensions, {channels, x, y, z}, with z fastest: the layout
     * of the ONNX models without their batch dimension, which is 1.  x, y
     * and z run towards right, anterior and superior.
     */
    typedef struct
    {
        int (*run)(void *ctx, const char *name, const int idims[4], const float *in,
                   const int odims[4], float *out); /**< returns 0 on success; it
                                        says itself, on stderr, what went
                                        wrong */
        void *ctx;                 /**< handed to run() */
    } CAT_Net;

#ifdef __cplusplus
}
#endif

#endif
