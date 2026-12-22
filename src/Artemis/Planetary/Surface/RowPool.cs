using System;
using System.Threading;

namespace Artemis.Planetary.Surface
{
    /// <summary>Persistent allocation-free parallel-for over grid rows.</summary>
    internal sealed class RowPool : IDisposable
    {
        private readonly Thread[] _threads;
        private readonly AutoResetEvent[] _wake;
        private readonly ManualResetEventSlim _done = new ManualResetEventSlim(false, 200);
        private Action<int>? _body;
        private int _next, _count, _pending;
        private volatile bool _stop;

        public RowPool(int workers)
        {
            _threads = new Thread[Math.Max(0, workers - 1)];
            _wake = new AutoResetEvent[_threads.Length];
            for (int i = 0; i < _threads.Length; i++)
            {
                var wake = _wake[i] = new AutoResetEvent(false);
                _threads[i] = new Thread(() => Loop(wake)) { IsBackground = true, Name = "PlanetSurface" };
                _threads[i].Start();
            }
        }

        public void For(int count, Action<int> body)
        {
            if (_threads.Length == 0)
            {
                for (int i = 0; i < count; i++) body(i);
                return;
            }
            _body = body;
            _count = count;
            _next = 0;
            _pending = _threads.Length;
            _done.Reset();
            for (int i = 0; i < _wake.Length; i++) _wake[i].Set();
            Drain();
            _done.Wait();
        }

        private void Drain()
        {
            var body = _body!;
            int i;
            while ((i = Interlocked.Increment(ref _next) - 1) < _count) body(i);
        }

        private void Loop(AutoResetEvent wake)
        {
            while (true)
            {
                wake.WaitOne();
                if (_stop) return;
                Drain();
                if (Interlocked.Decrement(ref _pending) == 0) _done.Set();
            }
        }

        public void Dispose()
        {
            if (_stop) return;
            _stop = true;
            foreach (var w in _wake) w.Set();
            foreach (var t in _threads) t.Join();
            foreach (var w in _wake) w.Dispose();
            _done.Dispose();
        }
    }
}
