# ONNX Runtime: the header of its C API

`onnxruntime_c_api.h` of ONNX Runtime 1.17.3 (MIT licence, see `LICENSE`), from the
NuGet package `Microsoft.ML.OnnxRuntime`, unchanged. Nothing of the library is here:
`Lib/CAT_NetOnnx.c` opens it at run time.

Its API is only ever extended, so this header works with every later version of the
library, and with 1.17 to 1.23, the last ones for Macs with an Intel processor. A newer
header would shut those out: it asks for the API version it was made for.
