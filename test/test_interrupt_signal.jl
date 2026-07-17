@testset "Ctrl+C is catchable in noninteractive Julia" begin
    if Sys.iswindows()
        script = raw"""
import os
import signal
import subprocess
import sys
import time

julia_code = 'using FerriteMaterialFitter; FerriteMaterialFitter.configure_interrupt_handling!(); println("ready"); flush(stdout); try while true sleep(0.1) end catch e; if e isa InterruptException; println("caught-interrupt"); exit(0); else println(typeof(e)); exit(2); end end'
cmd = ["julia", "--project=.", "-e", julia_code]
proc = subprocess.Popen(
    cmd,
    stdout=subprocess.PIPE,
    stderr=subprocess.STDOUT,
    text=True,
    creationflags=subprocess.CREATE_NEW_PROCESS_GROUP,
)
lines = []
deadline = time.time() + 60
while time.time() < deadline:
    line = proc.stdout.readline()
    if line:
        lines.append(line)
        if "ready" in line:
            break
    if proc.poll() is not None:
        break
else:
    proc.kill()
    out, _ = proc.communicate()
    print("".join(lines) + out)
    sys.exit(3)

if proc.poll() is not None:
    out, _ = proc.communicate()
    print("".join(lines) + out)
    sys.exit(proc.returncode)

time.sleep(1)
os.kill(proc.pid, signal.CTRL_C_EVENT)
out, _ = proc.communicate(timeout=30)
print("".join(lines) + out)
sys.exit(proc.returncode)
"""
        mktempdir() do dir
            wrapper = joinpath(dir, "ctrl_c_probe.py")
            write(wrapper, script)
            result = read(`python $wrapper`, String)
            @test occursin("caught-interrupt", result)
        end
    else
        @test isnothing(FerriteMaterialFitter.configure_interrupt_handling!())
    end
end
