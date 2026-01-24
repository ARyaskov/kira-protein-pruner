#include <math.h>

extern "C" __global__ void stage1_ca_distance(
    const float* x,
    const float* y,
    const float* z,
    float* out,
    int n
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n - 1) {
        return;
    }
    float dx = x[i + 1] - x[i];
    float dy = y[i + 1] - y[i];
    float dz = z[i + 1] - z[i];
    out[i] = sqrtf(dx * dx + dy * dy + dz * dz);
}
