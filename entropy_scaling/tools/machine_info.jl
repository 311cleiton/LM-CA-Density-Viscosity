# Hardware and software of the computer that runs the calculations of this folder, for the section "Software and hardware" of the report. Copied from param_degen_SAFTVRMie_binary/tools; EntropyScaling added to the list of packages.
# Julia's own information, and on Windows the computer model, the processor, the memory modules and the operating
# system from CIM (PowerShell). Prints no computer name and no user name.
#
# Run from this folder:
#   julia --project=julia_env tools/machine_info.jl > logs/machine_info.log
import Pkg
using Dates

println("================ MACHINE INFO: entropy_scaling (p03-viscosity) ================")
println("written: ", Dates.format(now(), "yyyy-mm-ddTHH:MM:SS"))
println()
println("Julia ", VERSION)
deps = Pkg.dependencies()
for name in ("Clapeyron", "EntropyScaling", "ForwardDiff")
    d = only(v for v in values(deps) if v.name == name)
    println(name, " ", d.version, d.is_tracking_path ? " (development copy)" : "")
end
cpu = Sys.cpu_info()
println("processor (Julia): ", strip(cpu[1].model), "; logical processors: ", length(cpu), "; LLVM target: ", Sys.CPU_NAME)
println("memory (Julia): ", round(Sys.total_memory() / 2^30, digits = 1), " GiB")

if Sys.iswindows()
    ps = raw"""
$cs = Get-CimInstance Win32_ComputerSystem
$p = Get-CimInstance Win32_Processor | Select-Object -First 1
$os = Get-CimInstance Win32_OperatingSystem
"computer: $($cs.Manufacturer) | $($cs.SystemFamily) | $($cs.Model)"
"processor: $($p.Name.Trim()) | cores $($p.NumberOfCores) | logical processors $($p.NumberOfLogicalProcessors) | base clock $($p.MaxClockSpeed) MHz"
Get-CimInstance Win32_PhysicalMemory | ForEach-Object { "memory module: $([math]::Round($_.Capacity / 1GB)) GB | $($_.Speed) MT/s" }
"operating system: $($os.Caption) | $($os.OSArchitecture) | version $($os.Version)"
"""
    out = read(`powershell -NoProfile -NonInteractive -Command $ps`, String)
    print(replace(out, "\r\n" => "\n"))
end
