using System;
using System.Globalization;
using System.IO;
using System.Threading;

namespace Artemis.Matter.Meshes
{
    /// <summary>A model file that cannot be read, with a message meant for the user.</summary>
    public sealed class MeshImportException : Exception
    {
        /// <summary>Creates the exception.</summary>
        public MeshImportException(string message, Exception? inner = null) : base(message, inner) { }
    }

    /// <summary>Limits and hooks of an import. Files are treated as untrusted.</summary>
    public sealed class MeshImportOptions
    {
        /// <summary>Largest file, or referenced file, that is read.</summary>
        public long MaxBytes { get; set; } = 256L << 20;
        /// <summary>Largest number of triangles.</summary>
        public int MaxTriangles { get; set; } = 2_000_000;
        /// <summary>Largest number of vertices.</summary>
        public int MaxVertices { get; set; } = 6_000_000;
        /// <summary>Stops the import.</summary>
        public CancellationToken Cancellation { get; set; }
        /// <summary>Receives 0..1.</summary>
        public IProgress<float>? Progress { get; set; }
        /// <summary>
        /// Returns the bytes of a file referenced by the model (relative path), or null. The
        /// default for <see cref="MeshImporter.Load(string, MeshImportOptions?)"/> reads only
        /// inside the folder of the model.
        /// </summary>
        public Func<string, byte[]?>? Resolve { get; set; }
    }

    /// <summary>Reads OBJ, STL, PLY, glTF and GLB models.</summary>
    public static class MeshImporter
    {
        /// <summary>Extensions that can be read, with the dot.</summary>
        public static readonly string[] Extensions = { ".obj", ".stl", ".ply", ".gltf", ".glb" };

        /// <summary>Reads a model file; referenced files must be in its folder or below.</summary>
        public static ImportedMesh Load(string path, MeshImportOptions? options = null)
        {
            options ??= new MeshImportOptions();
            byte[] data;
            string folder;
            try
            {
                var info = new FileInfo(path);
                if (!info.Exists) throw new MeshImportException("File not found: " + Path.GetFileName(path));
                if (info.Length > options.MaxBytes) throw new MeshImportException(TooLarge(info.Length, options));
                data = File.ReadAllBytes(path);
                folder = info.DirectoryName ?? ".";
            }
            catch (Exception ex) when (ex is IOException or UnauthorizedAccessException or ArgumentException or NotSupportedException)
            {
                throw new MeshImportException("Cannot read the file: " + ex.Message, ex);
            }
            var local = new MeshImportOptions
            {
                MaxBytes = options.MaxBytes, MaxTriangles = options.MaxTriangles, MaxVertices = options.MaxVertices,
                Cancellation = options.Cancellation, Progress = options.Progress,
                Resolve = options.Resolve ?? (name => ReadBeside(folder, name, options.MaxBytes)),
            };
            return Load(data, Path.GetExtension(path), local);
        }

        /// <summary>Reads a model from memory; <paramref name="extension"/> selects the format.</summary>
        public static ImportedMesh Load(byte[] data, string extension, MeshImportOptions? options = null)
        {
            if (data == null) throw new ArgumentNullException(nameof(data));
            options ??= new MeshImportOptions();
            if (data.Length > options.MaxBytes) throw new MeshImportException(TooLarge(data.Length, options));
            var mesh = new ImportedMesh();
            try
            {
                options.Cancellation.ThrowIfCancellationRequested();
                switch ((extension ?? "").TrimStart('.').ToLowerInvariant())
                {
                    case "obj": mesh.Format = "obj"; ObjReader.Read(data, mesh, options); break;
                    case "stl": mesh.Format = "stl"; StlReader.Read(data, mesh, options); break;
                    case "ply": mesh.Format = "ply"; PlyReader.Read(data, mesh, options); break;
                    case "gltf":
                    case "glb": mesh.Format = "gltf"; GltfReader.Read(data, mesh, options); break;
                    default: throw new MeshImportException("Unknown format: use OBJ, STL, PLY, glTF or GLB.");
                }
            }
            catch (Exception ex) when (ex is not MeshImportException and not OperationCanceledException)
            {
                throw new MeshImportException("The file is damaged or not supported: " + ex.Message, ex);
            }
            if (mesh.TriangleCount == 0) throw new MeshImportException("The file contains no triangles.");
            options.Progress?.Report(1);
            return mesh;
        }

        /// <summary>
        /// Full path of a file referenced by a model, or null when the name points outside the
        /// model folder (absolute paths, drive letters, URLs, "..").
        /// </summary>
        public static string? SafeReference(string folder, string name)
        {
            if (string.IsNullOrWhiteSpace(name) || name.Length > 512 || name.IndexOf('\0') >= 0 || name.IndexOf(':') >= 0) return null;
            string[] pieces = name.Replace('\\', '/').Split('/');
            string path = Path.GetFullPath(folder);
            if (pieces[0].Length == 0) return null;
            foreach (string piece in pieces)
            {
                if (piece.Length == 0 || piece == ".") continue;
                if (piece == "..") return null;
                path = Path.Combine(path, piece);
                // A link inside the folder must not lead out of it.
                var info = new FileInfo(path);
                if (info.Exists || Directory.Exists(path))
                    if ((File.GetAttributes(path) & FileAttributes.ReparsePoint) != 0) return null;
            }
            return path;
        }

        private static byte[]? ReadBeside(string folder, string name, long limit)
        {
            try
            {
                string? path = SafeReference(folder, name);
                if (path == null) return null;
                var info = new FileInfo(path);
                return info.Exists && info.Length <= limit ? File.ReadAllBytes(path) : null;
            }
            catch (Exception ex) when (ex is IOException or UnauthorizedAccessException or ArgumentException or NotSupportedException)
            {
                return null;
            }
        }

        private static string TooLarge(long bytes, MeshImportOptions o) => string.Format(CultureInfo.InvariantCulture,
            "The file is too large ({0:F0} MB, limit {1:F0} MB).", bytes / 1048576.0, o.MaxBytes / 1048576.0);

        internal static void CheckSize(ImportedMesh mesh, MeshImportOptions o)
        {
            if (mesh.Indices.Count / 3 > o.MaxTriangles) throw new MeshImportException($"Too many triangles (limit {o.MaxTriangles}).");
            if (mesh.Positions.Count > o.MaxVertices) throw new MeshImportException($"Too many vertices (limit {o.MaxVertices}).");
        }

        internal static uint Argb(float r, float g, float b, float a = 1f)
        {
            static uint Byte(float v) => v >= 1 ? 255u : v > 0 ? (uint)(v * 255f + 0.5f) : 0u;
            return Byte(a) << 24 | Byte(r) << 16 | Byte(g) << 8 | Byte(b);
        }

        internal static float LinearToSrgb(float v) =>
            v <= 0 ? 0 : v <= 0.0031308f ? 12.92f * v : 1.055f * (float)Math.Pow(Math.Min(v, 1f), 1 / 2.4) - 0.055f;
    }
}
