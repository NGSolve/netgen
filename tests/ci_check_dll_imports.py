# temporary CI diagnostics: list imports of netgen dlls missing in the dlls found at runtime
import os, re, subprocess, sys

def dumpbin(*args):
    return subprocess.run(["dumpbin", "/nologo", *args], capture_output=True, text=True).stdout

def imports(path):
    res, cur = {}, None
    for line in dumpbin("/imports", path).splitlines():
        m = re.match(r"^    (\S+\.(?:dll|DLL|pyd))$", line)
        if m:
            cur = res.setdefault(m.group(1).lower(), [])
            continue
        m = re.match(r"^\s+[0-9A-F]+\s+(\S+)$", line)
        if cur is not None and m:
            cur.append(m.group(1))
        m = re.match(r"^\s+Ordinal\s+(\d+)$", line)
        if cur is not None and m:
            cur.append("#" + m.group(1))
    return res

def exports(path):
    names = set()
    for line in dumpbin("/exports", path).splitlines():
        m = re.match(r"^\s+(\d+)\s+[0-9A-F]+\s+(?:[0-9A-F]{8}\s+)?(\S+)", line)
        if m:
            names.add(m.group(2))
            names.add("#" + m.group(1))
    return names

def find(name, dirs):
    for d in dirs:
        p = os.path.join(d, name)
        if os.path.exists(p):
            return p

install, *extra = sys.argv[1:]
dirs = [os.path.join(install, "bin"), os.path.dirname(sys.executable),
        os.path.join(os.path.dirname(sys.executable), "bin"),
        os.path.join(os.environ["SystemRoot"], "System32")] + extra + os.environ["PATH"].split(";")
targets = [os.path.join(install, "bin", n) for n in ("ngcore.dll", "nanobind.dll", "nglib.dll")]
targets.append(os.path.join(install, "Lib", "site-packages", "netgen", "libngpy.pyd"))
for t in targets:
    print("==", t)
    for dll, names in imports(t).items():
        p = find(dll, dirs)
        if p is None:
            print(f"  {dll}: NOT FOUND")
            continue
        missing = [n for n in names if n not in exports(p)]
        print(f"  {dll} -> {p}: {len(names)} imports, {len(missing)} missing")
        for n in missing[:30]:
            print("     ", n)
