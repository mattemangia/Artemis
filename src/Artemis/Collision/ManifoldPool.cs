using System.Collections.Generic;

namespace Artemis.Collision
{
    /// <summary>Manifold arrays reused from one step to the next, one list per length.</summary>
    internal sealed class ManifoldPool
    {
        private readonly List<ManifoldPoint[]>[] _free = new List<ManifoldPoint[]>[ContactManifold.MaxContacts + 1];
        private readonly int[] _used = new int[ContactManifold.MaxContacts + 1];

        public ManifoldPool()
        {
            for (int i = 0; i < _free.Length; i++) _free[i] = new List<ManifoldPoint[]>();
        }

        /// <summary>Takes back every array handed out so far.</summary>
        public void Reset() => System.Array.Clear(_used, 0, _used.Length);

        public ManifoldPoint[] Rent(int length)
        {
            var list = _free[length];
            int index = _used[length]++;
            if (index == list.Count) list.Add(new ManifoldPoint[length]);
            return list[index];
        }
    }
}
