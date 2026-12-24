//! How much memory there is for factors.

use std::path::Path;

/// Memory that is available without swapping in bytes, as far as the system tells.
///
/// Limits for a group of processes, such as those in a container, count as well.
pub fn available_memory() -> Option<f64> {
    weakform_kernels::release_freed_memory();
    let text = std::fs::read_to_string("/proc/meminfo").ok()?;
    let line = text.lines().find_map(|l| l.strip_prefix("MemAvailable:"))?;
    let whole = 1024.0
        * line
            .trim()
            .trim_end_matches("kB")
            .trim()
            .parse::<f64>()
            .ok()?;
    let groups = std::fs::read_to_string("/proc/self/cgroup").unwrap_or_default();
    let own = groups.lines().find_map(|line| line.strip_prefix("0::/"));
    let root = Path::new("/sys/fs/cgroup");
    let own = root.join(own.unwrap_or_default());
    let limits = own.ancestors().take_while(|path| path.starts_with(root));
    Some(limits.filter_map(left_in_group).fold(whole, f64::min))
}

fn left_in_group(group: &Path) -> Option<f64> {
    let read = |name: &str| std::fs::read_to_string(group.join(name)).ok();
    let limit: f64 = read("memory.max")?.trim().parse().ok()?;
    let used: f64 = read("memory.current")?.trim().parse().ok()?;
    // Files that were read before make room if necessary.
    let stat = read("memory.stat").unwrap_or_default();
    let files: f64 = stat
        .lines()
        .filter_map(|line| line.split_once(' '))
        .filter(|(name, _)| matches!(*name, "active_file" | "inactive_file"))
        .filter_map(|(_, size)| size.trim().parse::<f64>().ok())
        .sum();
    Some((limit - used + files).max(0.0))
}

#[cfg(test)]
mod tests {
    #[test]
    #[cfg(target_os = "linux")]
    fn there_is_some_memory() {
        let size = super::available_memory().unwrap();
        assert!(size > 1e6 && size < 1e15, "{size}");
    }
}
