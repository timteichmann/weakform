//! Memory that the process no longer uses.

/// Gives memory that was freed back to the system, as far as the allocator keeps it.
///
/// Other parts of a computation, and other programs, can only use it afterwards.
pub fn release_freed_memory() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        unsafe extern "C" {
            fn malloc_trim(pad: usize) -> i32;
        }
        // SAFETY: The function of the C library, which the standard library links, takes any
        // size, may be called from any thread and only touches memory that was freed.
        unsafe { malloc_trim(0) };
    }
}
