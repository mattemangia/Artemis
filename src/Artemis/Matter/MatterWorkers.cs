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
        // generation (24 bits) | chunk count (20) | next chunk (20): one word, so a
        // thread that wakes late can never claim work from a job that has ended.
        private long _ticket;
        private int _completed;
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

        /// <summary>
        /// Runs the job for every index, with at most <paramref name="helpers"/> other
        /// threads. The caller only ever waits for indices already being worked on,
        /// never for a thread that has not woken up.
        /// </summary>
        public void Run(Action<int> job, int chunks, int helpers)
        {
            helpers = Math.Min(helpers, Math.Min(_threads.Length, chunks - 1));
            if (helpers <= 0)
            {
                for (int i = 0; i < chunks; i++) job(i);
                return;
            }
            _job = job;
            Volatile.Write(ref _completed, 0);
            long generation = (Volatile.Read(ref _ticket) >> 40) + 1;
            Interlocked.Exchange(ref _ticket, (generation << 40) | ((long)chunks << 20));
            for (int i = 0; i < helpers; i++) _wake[i].Set();
            Work();
            var spin = new SpinWait();
            while (Volatile.Read(ref _completed) != chunks)
            {
                // Never Sleep(1): a millisecond is many substeps.
                if (spin.NextSpinWillYield) Thread.Yield();
                else spin.SpinOnce();
            }
            if (_error != null)
            {
                var error = _error;
                _error = null;
                throw new InvalidOperationException("Matter solver worker failed.", error);
            }
        }

        private void Work()
        {
            while (true)
            {
                long ticket = Volatile.Read(ref _ticket);
                int next = (int)(ticket & 0xFFFFF), chunks = (int)((ticket >> 20) & 0xFFFFF);
                if (next >= chunks) return;
                Action<int> job = _job;
                if (Interlocked.CompareExchange(ref _ticket, ticket + 1, ticket) != ticket) continue;
                try
                {
                    job(next);
                }
                catch (Exception e)
                {
                    _error = e;
                }
                Interlocked.Increment(ref _completed);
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
