// What the grid cannot draw, from the relief finer than it: a strait narrower than a cell still lets its share of the
// wave through, an island smaller than one still holds part of it back. Each face has an open share and each cell a
// share of sea that stores water; the fluxes are what leaves one cell and enters the other, so volume is kept, and
// no cell stores less than its widest face opens, so the same time step stays stable.
using System;

namespace Artemis.Planetary.Surface
{
    public sealed partial class SeaWaveField
    {
        // Open share of the face east of each cell and south of each face row, and share of each cell that holds water
        // (arrays laid out as the fields they belong to). Null: every cell is all sea or all land.
        internal sealed class Porosity
        {
            public float[] East = null!, South = null!, Storage = null!;
        }

        private Porosity? _porosity;
        // 1 / storage share of each cell.
        private readonly float[] _inverse;

        // Points along each side of a cell: the two pixels of a 2048 wide map in a cell of 1024, four in one of 512.
        private int Points => Width >= 1024 ? 2 : 4;

        // Sets the depth of the cells and finds what is open, from the depth at points finer than the cells.
        private Porosity Sample(Func<double, double, double, double, float> depth, int faces)
        {
            int points = Points, total = _depth.Length, h = Height;
            double dLat = Math.PI / h;
            var wet = new bool[total * points * points];
            var mean = new float[total];
            var share = new float[total];
            _pool.For(h, j =>
            {
                double dLon = 2 * Math.PI / _count[j];
                for (int i = 0; i < _count[j]; i++)
                {
                    int k = _start[j] + i, n = 0;
                    double sum = 0;
                    for (int y = 0; y < points; y++)
                        for (int x = 0; x < points; x++)
                        {
                            float d = depth(Math.PI / 2 - (j + (y + 0.5) / points) * dLat, -Math.PI + (i + (x + 0.5) / points) * dLon,
                                dLat / points, dLon / points);
                            if (!(d > Dry)) continue;
                            wet[(k * points + y) * points + x] = true;
                            sum += d;
                            n++;
                        }
                    share[k] = n / (float)(points * points);
                    mean[k] = n > 0 ? (float)(sum / n) : 0;
                }
            });
            var p = new Porosity { East = new float[total], South = new float[faces], Storage = new float[total] };
            var widest = new float[total];
            Span<bool> band = stackalloc bool[16];
            int half = points / 2;
            for (int j = 0; j < h; j++)
            {
                int n = _count[j];
                for (int i = 0; i < n; i++)
                {
                    int a = _start[j] + i, b = _start[j] + (i + 1) % n;
                    // From the middle of one cell to the middle of the next: its east half and the other's west half.
                    for (int y = 0; y < points; y++)
                        for (int x = 0; x < points; x++)
                            band[y * points + x] = wet[((x < half ? a : b) * points + y) * points + (x < half ? half + x : x - half)];
                    p.East[a] = Open(band, points);
                    widest[a] = Math.Max(widest[a], p.East[a]);
                    widest[b] = Math.Max(widest[b], p.East[a]);
                }
                if (j == h - 1) continue;
                int m = _edge[j], e = _edgeStart[j], below = _count[j + 1];
                for (int i = 0; i < m; i++)
                {
                    int a = _start[j] + i * n / m, b = _start[j + 1] + i * below / m;
                    // Where a row is coarser, a face of the finer one meets only its half of the wide cell.
                    for (int y = 0; y < points; y++)
                        for (int x = 0; x < points; x++)
                        {
                            bool north = x < half;
                            int count = north ? n : below, column = count == m ? y : (i % (m / count)) * half + y * count / m;
                            // Along the second index runs the way through the face: south.
                            band[y * points + x] = wet[((north ? a : b) * points + (north ? half + x : x - half)) * points + column];
                        }
                    p.South[e + i] = Open(band, points);
                    widest[a] = Math.Max(widest[a], p.South[e + i]);
                    widest[b] = Math.Max(widest[b], p.South[e + i]);
                }
            }
            for (int j = 0; j < h; j++)
                for (int k = _start[j], end = k + _count[j]; k < end; k++)
                {
                    // Sea where water can get in or out, or where it is at least half of the cell.
                    bool sea = widest[k] > 0 || share[k] >= 0.5f;
                    _depth[k] = sea ? mean[k] : 0;
                    p.Storage[k] = sea ? Math.Min(1, Math.Max(share[k], widest[k])) : 1;
                }
            for (int j = 0; j < h; j++)
            {
                int k = _start[j], n = _count[j];
                p.Storage[k - 1] = p.Storage[k + n - 1];
                p.Storage[k + n] = p.Storage[k];
            }
            return p;
        }

        // Share of a face that water gets through: the narrowest cross section of the band, none if no water path
        // crosses it. Rows of the band run across the face, columns along the way through.
        private static float Open(ReadOnlySpan<bool> band, int points)
        {
            Span<bool> reached = stackalloc bool[16];
            for (int y = 0; y < points; y++) reached[y * points] = band[y * points];
            for (bool more = true; more;)
            {
                more = false;
                for (int y = 0; y < points; y++)
                    for (int x = 0; x < points; x++)
                    {
                        int at = y * points + x;
                        if (reached[at] || !band[at]) continue;
                        if (x > 0 && reached[at - 1] || x < points - 1 && reached[at + 1]
                            || y > 0 && reached[at - points] || y < points - 1 && reached[at + points]) reached[at] = more = true;
                    }
            }
            bool through = false;
            for (int y = 0; y < points; y++) through |= reached[y * points + points - 1];
            if (!through) return 0;
            int least = points;
            for (int x = 0; x < points; x++)
            {
                int n = 0;
                for (int y = 0; y < points; y++)
                    if (band[y * points + x]) n++;
                least = Math.Min(least, n);
            }
            return least / (float)points;
        }

        private void WriteCells(StateWriter w, float[] field)
        {
            var cells = new float[Cells];
            for (int j = 0, at = 0; j < Height; at += _count[j++]) Array.Copy(field, _start[j], cells, at, _count[j]);
            w.Array(cells, cells.Length);
        }

        private static Porosity ReadPorosity(StateReader r, int width, int cells, int total, int faces)
        {
            var p = new Porosity { East = new float[total], Storage = new float[total] };
            foreach (var field in new[] { p.Storage, p.East })
            {
                var from = r.Floats(cells, 0);
                for (int j = 0, at = 0, k = 1; j < width / 2; j++)
                {
                    int n = Columns(width, j);
                    Array.Copy(from, at, field, k, n);
                    field[k - 1] = field[k + n - 1];
                    field[k + n] = field[k];
                    at += n;
                    k += n + 2;
                }
            }
            p.South = r.Floats(faces, 0);
            // A cell that stored nothing would never settle.
            for (int k = 0; k < total; k++) p.Storage[k] = Math.Min(1, Math.Max(0.05f, p.Storage[k]));
            return p;
        }

        // Takes out of a drawn map what lives at the scale of the grid (two cells to a wave) and lets the rest be: a
        // fourth difference along both directions, over the sea only. Across a coast the sea is taken to go on flat.
        private void Smooth(Span<float> image, ReadOnlySpan<bool> wet)
        {
            int w = Width, h = Height;
            var from = new float[w * h];
            for (int pass = 0; pass < 2; pass++)
            {
                image.Slice(0, w * h).CopyTo(from);
                for (int j = 0; j < h; j++)
                {
                    // Cells of the rows near the poles cover several pixels of the image.
                    int step = pass == 0 ? w / _count[j] : w;
                    for (int i = 0; i < w; i++)
                    {
                        int p = j * w + i;
                        if (!wet[p]) continue;
                        float here = from[p];
                        int a = pass == 0 ? j * w + (i + w - step) % w : p - step, aa = pass == 0 ? j * w + (i + w - 2 * step) % w : p - 2 * step;
                        int b = pass == 0 ? j * w + (i + step) % w : p + step, bb = pass == 0 ? j * w + (i + 2 * step) % w : p + 2 * step;
                        float one = At(from, wet, a, here), two = At(from, wet, aa, one), three = At(from, wet, b, here), four = At(from, wet, bb, three);
                        image[p] = here - (two - 4 * one + 6 * here - 4 * three + four) / 16;
                    }
                }
            }

            static float At(float[] from, ReadOnlySpan<bool> wet, int p, float otherwise) =>
                p >= 0 && p < from.Length && wet[p] ? from[p] : otherwise;
        }
    }
}
