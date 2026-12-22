using System;
using System.Threading;

namespace Artemis.Matter
{
    /// <summary>Fork-join over chunk indices with persistent threads and no per-call allocation.</summary>
    internal sealed class MatterWorkers : IDisposable
    {
        private readonly Thread[] _threads;
        private readonly ManualResetEventSlim[] _wake;
        private Action<int> _job = _ => { };
        private int _chunks, _next, _pending;
        private Exception? _error;
        private volatile bool _stop;

        public MatterWorkers(int workers)
        {
            _threads = new Thread[workers];
            _wake = new ManualResetEventSlim[workers];
            for (int i = 0; i < workers; i++)
            {
                var wake = new ManualResetEventSlim(false, 200);
                _wake[i] = wake;
                _threads[i] = new Thread(() => Loop(wake)) { IsBackground = true, Name = "Matter worker" };
                _threads[i].Start();
            }
        }

        public void Run(Action<int> job, int chunks)
        {
            if (chunks <= 1 || _threads.Length == 0)
            {
                for (int i = 0; i < chunks; i++) job(i);
                return;
            }
            _job = job;
            _chunks = chunks;
            _next = 0;
            int helpers = Math.Min(_threads.Length, chunks - 1);
            Volatile.Write(ref _pending, helpers);
            for (int i = 0; i < helpers; i++) _wake[i].Set();
            Work();
            var spin = new SpinWait();
            while (Volatile.Read(ref _pending) != 0) spin.SpinOnce();
            if (_error != null)
            {
                var error = _error;
                _error = null;
                throw new InvalidOperationException("Matter solver worker failed.", error);
            }
        }

        private void Work()
        {
            try
            {
                while (true)
                {
                    int chunk = Interlocked.Increment(ref _next) - 1;
                    if (chunk >= _chunks) break;
                    _job(chunk);
                }
            }
            catch (Exception e)
            {
                _error = e;
            }
        }

        private void Loop(ManualResetEventSlim wake)
        {
            while (true)
            {
                wake.Wait();
                wake.Reset();
                if (_stop) return;
                Work();
                Interlocked.Decrement(ref _pending);
            }
        }

        public void Dispose()
        {
            if (_stop) return;
            _stop = true;
            foreach (var w in _wake) w.Set();
            foreach (var t in _threads) t.Join(1000);
        }
    }
}
