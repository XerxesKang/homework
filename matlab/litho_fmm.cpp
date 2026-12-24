// Optional first-order fast marching solver. Build in MATLAB with
// mex -O litho_fmm.cpp
#include "mex.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <queue>
#include <utility>
#include <vector>

namespace {
using Index = std::size_t;
using Entry = std::pair<double, Index>;

class Front {
    const double *speed;
    double *t;
    const double limit;
    Index dim[3], stride[3];
    double weight[3];
    std::vector<unsigned char> frozen;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> heap;

    Index coordinate(Index i, int axis) const {
        return (i / stride[axis]) % dim[axis];
    }

    double update(Index i) const {
        // Sort the earliest accepted neighbor on each axis with its weight.
        std::pair<double, double> a[3];
        for (int k = 0; k < 3; ++k) {
            const Index x = coordinate(i, k), s = stride[k];
            double v = std::numeric_limits<double>::infinity();
            if (x > 0 && frozen[i - s]) v = t[i - s];
            if (x + 1 < dim[k] && frozen[i + s]) v = std::min(v, t[i + s]);
            a[k] = {v, weight[k]};
        }
        std::sort(a, a + 3);
        // Incremental weighted variance avoids subtracting large arrival times.
        const double slowness = 1 / speed[i];
        double mean = a[0].first, w = a[0].second, residual = slowness * slowness;
        double root = mean + slowness / std::sqrt(w);
        for (int k = 1; k < 3 && root > a[k].first; ++k) {
            const double gap = a[k].first - mean, wk = a[k].second;
            residual -= gap * gap * w * wk / (w + wk);
            w += wk;
            mean += gap * wk / w;
            root = mean + std::sqrt(std::max(0.0, residual / w));
        }
        return root;
    }

    void relax(Index i) {
        if (frozen[i]) return;
        const double v = update(i);
        if (v < t[i]) {
            t[i] = v;
            // Keep one tentative layer for sub-voxel interpolation, but
            // never expand cells beyond the requested development time.
            if (v <= limit) heap.emplace(v, i);
        }
    }

public:
    Front(const double *rate, double *out, const mwSize *shape, const double *h,
          Index count, double stop) : speed(rate), t(out), limit(stop), frozen(count, 0) {
        for (int k = 0; k < 3; ++k) {
            dim[k] = shape[k];
            stride[k] = k ? stride[k-1] * dim[k-1] : 1;
            weight[k] = 1 / (h[k] * h[k]);
        }
        std::fill(t, t + count, std::numeric_limits<double>::infinity());
    }

    void run() {
        const Index plane = stride[2];
        std::fill(t, t + plane, 0.0);
        std::fill(frozen.begin(), frozen.begin() + plane, 1);
        for (Index i = plane; i < 2 * plane; ++i) relax(i);
        while (!heap.empty()) {
            const Index i = heap.top().second;
            heap.pop();
            if (frozen[i]) continue; // discard superseded trial entries
            frozen[i] = 1;
            for (int k = 0; k < 3; ++k) {
                const Index x = coordinate(i, k);
                if (x > 0) relax(i - stride[k]);
                if (x + 1 < dim[k]) relax(i + stride[k]);
            }
        }
    }
};
}

void mexFunction(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs) {
    if ((nrhs != 2 && nrhs != 3) || nlhs != 1 || mxGetNumberOfDimensions(prhs[0]) != 3 ||
        mxGetNumberOfElements(prhs[1]) != 3 || mxIsEmpty(prhs[0]))
        mexErrMsgIdAndTxt("LithoLab:shape", "T = litho_fmm(rate3D, [dy dx dz], optional_limit)");
    for (int k = 0; k < 2; ++k) {
        if (!mxIsDouble(prhs[k]) || mxIsComplex(prhs[k]) || mxIsSparse(prhs[k]))
            mexErrMsgIdAndTxt("LithoLab:type", "Expected real full double arrays.");
        const double *p = mxGetPr(prhs[k]);
        for (Index i = 0; i < mxGetNumberOfElements(prhs[k]); ++i)
            if (!std::isfinite(p[i]) || p[i] <= 0)
                mexErrMsgIdAndTxt("LithoLab:value", "Expected finite positive inputs.");
    }
    double limit = std::numeric_limits<double>::infinity();
    if (nrhs == 3) {
        if (!mxIsDouble(prhs[2]) || mxIsComplex(prhs[2]) ||
            mxGetNumberOfElements(prhs[2]) != 1 || !(mxGetScalar(prhs[2]) >= 0))
            mexErrMsgIdAndTxt("LithoLab:time", "Expected a nonnegative time limit.");
        limit = mxGetScalar(prhs[2]);
    }
    const mwSize *dims = mxGetDimensions(prhs[0]);
    if (dims[2] < 2) mexErrMsgIdAndTxt("LithoLab:depth", "Need at least two planes.");
    plhs[0] = mxCreateNumericArray(3, dims, mxDOUBLE_CLASS, mxREAL);
    try {
        Front solver(mxGetPr(prhs[0]),mxGetPr(plhs[0]),dims,mxGetPr(prhs[1]),
                     mxGetNumberOfElements(prhs[0]), limit);
        solver.run();
    } catch (const std::exception& e) {
        mexErrMsgIdAndTxt("LithoLab:solver", "%s", e.what());
    }
}
