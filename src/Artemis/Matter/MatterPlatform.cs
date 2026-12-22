using System;
using System.Runtime.InteropServices;

namespace Artemis.Matter
{
    // How many threads to use when the settings leave it open.
    public sealed partial class MatterWorld
    {
        private static readonly int DefaultThreads = ChooseThreads(Environment.ProcessorCount, ApplePerformanceCores());

        // Apple silicon mixes fast and slow cores. Every substep ends by waiting for the
        // last chunk, so a thread on a slow core can hold all the others up: use as many
        // threads as there are fast cores. Zero or nonsense means "unknown".
        private static int ChooseThreads(int processors, int performanceCores) =>
            performanceCores > 0 && performanceCores < processors ? performanceCores : processors;

        // The number of performance cores on macOS; 0 elsewhere or if it cannot be read.
        private static int ApplePerformanceCores()
        {
            try
            {
                if (!RuntimeInformation.IsOSPlatform(OSPlatform.OSX)) return 0;
                IntPtr size = (IntPtr)sizeof(int);
                return SysctlByName("hw.perflevel0.logicalcpu", out int cores, ref size, IntPtr.Zero, IntPtr.Zero) == 0 ? cores : 0;
            }
            catch (Exception)
            {
                return 0;
            }
        }

        [DllImport("libSystem.dylib", EntryPoint = "sysctlbyname")]
        private static extern int SysctlByName(string name, out int value, ref IntPtr size, IntPtr newValue, IntPtr newSize);
    }
}
