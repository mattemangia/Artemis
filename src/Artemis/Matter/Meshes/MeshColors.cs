using System;
using System.Collections.Generic;
using Vector2 = System.Numerics.Vector2;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter.Meshes
{
    /// <summary>A decoded texture: 8 bit RGBA, rows from the top.</summary>
    public sealed class MeshImage
    {
        /// <summary>Creates an image.</summary>
        public MeshImage(int width, int height, byte[] rgba)
        {
            if (rgba == null) throw new ArgumentNullException(nameof(rgba));
            if (width <= 0 || height <= 0 || rgba.Length < 4L * width * height) throw new ArgumentException("Invalid image.");
            Width = width; Height = height; Rgba = rgba;
        }

        /// <summary>Width in pixels.</summary>
        public int Width { get; }
        /// <summary>Height in pixels.</summary>
        public int Height { get; }
        /// <summary>Pixels.</summary>
        public byte[] Rgba { get; }
    }

    /// <summary>
    /// The colour of a model at a point: vertex colours, else texture, else the part's base
    /// colour. The library does not decode images: give a decoder to use textures.
    /// </summary>
    public sealed class MeshColors
    {
        private readonly ImportedMesh _model;
        private readonly MeshImage?[] _images;

        /// <summary>Prepares the colours of a model.</summary>
        public MeshColors(ImportedMesh model, Func<byte[], MeshImage?>? decode = null)
        {
            _model = model ?? throw new ArgumentNullException(nameof(model));
            _images = new MeshImage?[model.Textures.Count];
            for (int i = 0; i < _images.Length; i++) _images[i] = decode?.Invoke(model.Textures[i]);
        }

        /// <summary>Whether the model carries any colour.</summary>
        public bool Any
        {
            get
            {
                if (_model.VertexColors.Count > 0) return true;
                foreach (MeshPart p in _model.Parts)
                    if (p.Color != 0 || p.Texture >= 0 && p.Texture < _images.Length && _images[p.Texture] != null) return true;
                return false;
            }
        }

        /// <summary>
        /// Colour as 0xFFRRGGBB of the model surface nearest to a filled point of the volume;
        /// 0 when the model gives none (use the material's colour).
        /// </summary>
        public uint At(MeshVolume volume, Vector3 point)
        {
            int t = volume.TriangleAt(point);
            return t < 0 ? 0 : OnTriangle(t, point);
        }

        /// <summary>Colour of a triangle next to a point.</summary>
        public uint OnTriangle(int triangle, Vector3 point)
        {
            if (triangle < 0 || triangle >= _model.TriangleCount) return 0;
            int i = _model.Indices[3 * triangle], j = _model.Indices[3 * triangle + 1], k = _model.Indices[3 * triangle + 2];
            int p = _model.TrianglePart[triangle];
            MeshPart? part = p >= 0 && p < _model.Parts.Count ? _model.Parts[p] : null;
            uint baseColor = part?.Color ?? 0;
            Vector3 w = Weights(_model.Positions[i], _model.Positions[j], _model.Positions[k], point);

            if (_model.VertexColors.Count == _model.Positions.Count)
            {
                uint a = _model.VertexColors[i], b = _model.VertexColors[j], c = _model.VertexColors[k];
                if (a != 0 && b != 0 && c != 0)
                {
                    uint mix = 0xFF000000u;
                    for (int shift = 0; shift <= 16; shift += 8)
                    {
                        float v = ((a >> shift) & 255) * w.X + ((b >> shift) & 255) * w.Y + ((c >> shift) & 255) * w.Z;
                        mix |= (uint)Math.Max(0, Math.Min(255, v + 0.5f)) << shift;
                    }
                    return mix;
                }
            }
            if (part != null && part.Texture >= 0 && part.Texture < _images.Length && _images[part.Texture] is MeshImage image
                && _model.TexCoords.Count == _model.Positions.Count)
            {
                Vector2 uv = _model.TexCoords[i] * w.X + _model.TexCoords[j] * w.Y + _model.TexCoords[k] * w.Z;
                float u = uv.X - (float)Math.Floor(uv.X), t = uv.Y - (float)Math.Floor(uv.Y);
                if (u >= 0 && t >= 0)
                {
                    int x = Math.Min(image.Width - 1, (int)(u * image.Width)), y = Math.Min(image.Height - 1, (int)(t * image.Height));
                    int at = 4 * (y * image.Width + x);
                    uint color = 0xFF000000u;
                    for (int n = 0; n < 3; n++)
                    {
                        int shift = 16 - 8 * n;
                        uint factor = baseColor == 0 ? 255 : (baseColor >> shift) & 255;
                        color |= image.Rgba[at + n] * factor / 255 << shift;
                    }
                    return color;
                }
            }
            return baseColor == 0 ? 0 : baseColor | 0xFF000000u;
        }

        // Barycentric weights of the point of the triangle's plane closest to p, clamped.
        private static Vector3 Weights(Vector3 a, Vector3 b, Vector3 c, Vector3 p)
        {
            Vector3 e0 = b - a, e1 = c - a, e2 = p - a;
            float d00 = Vector3.Dot(e0, e0), d01 = Vector3.Dot(e0, e1), d11 = Vector3.Dot(e1, e1),
                d20 = Vector3.Dot(e2, e0), d21 = Vector3.Dot(e2, e1);
            float d = d00 * d11 - d01 * d01;
            if (!(Math.Abs(d) > 0)) return new Vector3(1, 0, 0);
            float v = Math.Max(0, Math.Min(1, (d11 * d20 - d01 * d21) / d));
            float w = Math.Max(0, Math.Min(1, (d00 * d21 - d01 * d20) / d));
            float u = Math.Max(0, 1 - v - w);
            float sum = u + v + w;
            return new Vector3(u / sum, v / sum, w / sum);
        }
    }
}
