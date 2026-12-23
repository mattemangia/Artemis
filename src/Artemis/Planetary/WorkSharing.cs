using System;
using System.Threading;
using System.Threading.Tasks;

namespace Artemis.Planetary
{
    /// <summary>
    /// Items handed out one at a time. Parallel.For gives each thread growing ranges, and a range that
    /// ends up on a slow core keeps all the fast ones waiting.
    /// </summary>
    internal sealed class WorkSharing
    {
        private int _next, _count;
        private Action<int>? _job;
        private readonly Action<int> _worker;

        public WorkSharing() => _worker = Work;

        /// <summary>Runs the job for 0..count-1 and returns when all are done. Not reentrant.</summary>
        public void Run(int count, Action<int> job, ParallelOptions options)
        {
            int threads = options.MaxDegreeOfParallelism > 0 ? options.MaxDegreeOfParallelism : Environment.ProcessorCount;
            threads = Math.Min(threads, count);
            if (threads <= 1)
            {
                for (int i = 0; i < count; i++) job(i);
                return;
            }
            _next = -1;
            _count = count;
            _job = job;
            Parallel.For(0, threads, options, _worker);
        }

        private void Work(int worker)
        {
            var job = _job!;
            for (int i = Interlocked.Increment(ref _next); i < _count; i = Interlocked.Increment(ref _next)) job(i);
        }
    }
}
