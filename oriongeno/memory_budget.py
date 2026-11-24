"""Linux host/cgroup memory discovery without optional dependencies."""

from pathlib import Path


def available_memory_bytes(meminfo="/proc/meminfo", cgroup_root="/sys/fs/cgroup",
                           membership="/proc/self/cgroup"):
    values = {}
    for line in Path(meminfo).read_text().splitlines():
        key, value = line.split(":", 1)
        values[key] = int(value.split()[0]) * 1024
    available = values.get("MemAvailable", values.get("MemFree", 0))
    candidates = [available]
    root = Path(cgroup_root)
    locations = {root, root / "memory"}
    try:
        for line in Path(membership).read_text().splitlines():
            _identifier, controllers, relative = line.split(":", 2)
            if controllers and "memory" not in controllers.split(","):
                continue
            base = root / "memory" if controllers else root
            path = base / relative.lstrip("/")
            if path.is_relative_to(base) and ".." not in path.parts:
                locations.update([path, *[p for p in path.parents if p.is_relative_to(base)]])
    except OSError:
        pass
    for location in locations:
        for limit_file, usage_file in (("memory.max", "memory.current"),
                                       ("memory.limit_in_bytes", "memory.usage_in_bytes")):
            try:
                limit = int((location / limit_file).read_text().strip())
                used = int((location / usage_file).read_text().strip())
            except (OSError, ValueError):
                continue
            candidates.append(max(0, limit - used))
    return min(candidates)


def workflow_memory_mb(configured="auto", *, available=None):
    available = available_memory_bytes() if available is None else available
    budget = int(available * 0.8 // 1024**2)
    if budget < 1:
        raise ValueError("No available memory for workflow jobs")
    if configured != "auto":
        if isinstance(configured, bool) or int(configured) != float(configured) or int(configured) < 1:
            raise ValueError("memory_mb must be auto or a positive integer")
        budget = min(budget, int(configured))
    return budget
