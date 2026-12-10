// Exact nearest neighbors on a unit sphere. A linear objective on a convex
// polytope attains a global maximum at any vertex with no improving edge.
// Cube-face lookup tables supply starting vertices only.
#include <algorithm>
#include <cmath>

struct Point { double x[3]; };
struct Graph {
    const int *offset, *neighbor, *seed;
};

static int nearest(const Point *points, const Point &q, const Graph &g, int cell) {
    auto dot = [&](int i) {
        return points[i].x[0]*q.x[0] + points[i].x[1]*q.x[1] + points[i].x[2]*q.x[2];
    };
    int current = g.seed[cell];
    double best = dot(current);
    for (;;) {
        int next = current;
        for (int k = g.offset[current]; k < g.offset[current + 1]; ++k) {
            int v = g.neighbor[k];
            double d = dot(v);
            if (d > best || (d == best && v < next)) { next = v; best = d; }
        }
        if (next == current) return current;
        current = next;
    }
}

extern "C" void lookup(int count, int width, const Point *points, const int *target,
                       const int *parcel, const double *rotation, const Graph *graphs,
                       double *scores, int *source, int *wall) {
    *wall = 0;
    for (int k = 0; k < count; ++k) {
        const Point &p = points[target[k]];
        Point q;
        // Row vector p times R equals the transpose of R^{-1} p.
        for (int j=0; j<3; ++j)
            q.x[j] = p.x[0]*rotation[j] + p.x[1]*rotation[3+j] + p.x[2]*rotation[6+j];
        int a = 0;
        for (int j=1; j<3; ++j) if (std::abs(q.x[j]) > std::abs(q.x[a])) a=j;
        auto bin = [&](int j) {
            return std::clamp(int((1 + q.x[j] / std::abs(q.x[a])) * (0.5*width)),0,width-1);
        };
        int face = 2*a + (q.x[a] < 0);
        int cell = (face*width + bin((a+1)%3))*width + bin((a+2)%3);
        int inside = nearest(points,q,graphs[0],cell);
        int outside = nearest(points,q,graphs[1],cell);
        auto chord = [&](int i) {
            double s=0;
            for (int j=0; j<3; ++j) { double diff = q.x[j]-points[i].x[j]; s += diff*diff; }
            return std::sqrt(s);
        };
        double di=chord(inside), d0=chord(outside);
        source[k] = di < d0 ? inside : outside;
        scores[k] = 2*(std::asin(std::min(1.,0.5*d0)) - std::asin(std::min(1.,0.5*di)));
        *wall += parcel[nearest(points,q,graphs[2],cell)] == 0;
    }
}
