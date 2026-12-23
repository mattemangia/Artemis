using System;
using System.IO;
using System.Runtime.InteropServices;
using System.Text;
using Artemis.Core;

namespace Artemis.Planetary
{
    /// <summary>Writes the binary state of a planetary simulation (little endian).</summary>
    public sealed class StateWriter
    {
        private readonly BinaryWriter _w;
        /// <summary>Writes into a stream, which stays open.</summary>
        public StateWriter(Stream stream) => _w = new BinaryWriter(stream, Encoding.UTF8, true);

        /// <summary>A byte.</summary>
        public void Byte(byte v) => _w.Write(v);
        /// <summary>A flag.</summary>
        public void Bool(bool v) => _w.Write(v);
        /// <summary>A 32 bit integer.</summary>
        public void Int(int v) => _w.Write(v);
        /// <summary>A 64 bit integer.</summary>
        public void Long(long v) => _w.Write(v);
        /// <summary>A colour or other unsigned value.</summary>
        public void UInt(uint v) => _w.Write(v);
        /// <summary>A float.</summary>
        public void Float(float v) => _w.Write(v);
        /// <summary>A double.</summary>
        public void Double(double v) => _w.Write(v);
        /// <summary>A vector.</summary>
        public void Vector(Vector3D v) { _w.Write(v.X); _w.Write(v.Y); _w.Write(v.Z); }
        /// <summary>A string (length in bytes, then UTF-8).</summary>
        public void Text(string? s)
        {
            var bytes = Encoding.UTF8.GetBytes(s ?? "");
            _w.Write(bytes.Length);
            _w.Write(bytes);
        }
        /// <summary>The first <paramref name="count"/> values of an array, without the count.</summary>
        public void Array<T>(T[] values, int count) where T : unmanaged =>
            _w.Write(MemoryMarshal.AsBytes(new ReadOnlySpan<T>(values, 0, count)));
    }

    /// <summary>
    /// Reads what <see cref="StateWriter"/> wrote. The data may come from anyone: every read is
    /// bounded by the data that is really there, and numbers must be finite and in range. Anything
    /// wrong raises <see cref="InvalidDataException"/>.
    /// </summary>
    public sealed class StateReader
    {
        private readonly byte[] _data;
        private int _at;

        /// <summary>Reads from a block of bytes.</summary>
        public StateReader(byte[] data) => _data = data;

        /// <summary>True when everything has been read.</summary>
        public bool AtEnd => _at == _data.Length;

        private ReadOnlySpan<byte> Take(int length)
        {
            if (length < 0 || length > _data.Length - _at) throw Bad("data ends too early");
            var span = new ReadOnlySpan<byte>(_data, _at, length);
            _at += length;
            return span;
        }

        /// <summary>The error for malformed data.</summary>
        public static InvalidDataException Bad(string what) => new InvalidDataException("Invalid state: " + what);

        /// <summary>A byte below <paramref name="end"/>.</summary>
        public byte Byte(int end = 256)
        {
            byte v = Take(1)[0];
            if (v >= end) throw Bad("value out of range");
            return v;
        }
        /// <summary>A flag.</summary>
        public bool Bool() => Byte(2) != 0;
        /// <summary>An integer in [min, max].</summary>
        public int Int(int min, int max)
        {
            int v = MemoryMarshal.Read<int>(Take(4));
            if (v < min || v > max) throw Bad("integer out of range");
            return v;
        }
        /// <summary>A non negative 64 bit integer up to <paramref name="max"/>.</summary>
        public long Long(long max)
        {
            long v = MemoryMarshal.Read<long>(Take(8));
            if (v < 0 || v > max) throw Bad("integer out of range");
            return v;
        }
        /// <summary>An unsigned value.</summary>
        public uint UInt() => MemoryMarshal.Read<uint>(Take(4));
        /// <summary>A finite float.</summary>
        public float Float()
        {
            float v = MemoryMarshal.Read<float>(Take(4));
            if (float.IsNaN(v) || float.IsInfinity(v)) throw Bad("number not finite");
            return v;
        }
        /// <summary>A finite double of at most <paramref name="limit"/> in size.</summary>
        public double Double(double limit = 1e60)
        {
            double v = MemoryMarshal.Read<double>(Take(8));
            if (!(Math.Abs(v) <= limit)) throw Bad("number not finite or too large");
            return v;
        }
        /// <summary>A finite double in [min, max].</summary>
        public double Range(double min, double max)
        {
            double v = Double(double.MaxValue);
            if (v < min || v > max) throw Bad("number out of range");
            return v;
        }
        /// <summary>A vector with finite components of at most <paramref name="limit"/>.</summary>
        public Vector3D Vector(double limit = 1e30) => new Vector3D(Double(limit), Double(limit), Double(limit));
        /// <summary>A string of at most <paramref name="max"/> bytes.</summary>
        public string Text(int max = 1024) => Encoding.UTF8.GetString(Take(Int(0, max)));
        /// <summary>A number of items, each at least <paramref name="bytesEach"/> long, that the data can hold.</summary>
        public int Count(int max, int bytesEach)
        {
            int n = Int(0, max);
            if ((long)n * bytesEach > _data.Length - _at) throw Bad("count larger than the data");
            return n;
        }
        /// <summary>Raw values; the caller checks them.</summary>
        public T[] Array<T>(int count) where T : unmanaged
        {
            long length = (long)count * Marshal.SizeOf<T>();
            if (count < 0 || length > int.MaxValue) throw Bad("array too large");
            return MemoryMarshal.Cast<byte, T>(Take((int)length)).ToArray();
        }
        /// <summary>Finite floats of at most <paramref name="limit"/>, at least <paramref name="min"/>.</summary>
        public float[] Floats(int count, float min = -1e30f, float limit = 1e30f)
        {
            var a = Array<float>(count);
            foreach (float v in a)
                if (!(v >= min && v <= limit)) throw Bad("number not finite or out of range");
            return a;
        }
        /// <summary>Finite doubles in [min, limit].</summary>
        public double[] Doubles(int count, double min = -1e40, double limit = 1e40)
        {
            var a = Array<double>(count);
            foreach (double v in a)
                if (!(v >= min && v <= limit)) throw Bad("number not finite or out of range");
            return a;
        }
    }
}
