//! Messages with open files between programs.
//!
//! The standard library cannot send them yet, so the functions of the system are called
//! here. This is the only unsafe code of this crate.
#![allow(unsafe_code)]

use std::ffi::{c_int, c_void};
use std::io;
use std::os::fd::{AsRawFd, BorrowedFd, FromRawFd, OwnedFd};
use std::os::unix::net::UnixStream;

/// Most files that the system passes with one message in this program, which is as many
/// as Wayland uses.
const MOST: usize = 28;
/// Words for the head of a list of files and the list.
const WORDS: usize = 4 + MOST;
const SOL_SOCKET: c_int = 1;
const SCM_RIGHTS: c_int = 1;
/// Files are not left open in programs that this one starts.
const CLOSE_ON_EXEC: c_int = 0x4000_0000;
/// Bytes of the length, the level and the kind of additional data.
const HEAD: usize = size_of::<usize>() + 8;

/// `struct iovec`
#[repr(C)]
struct Part {
    start: *mut c_void,
    length: usize,
}

/// `struct msghdr` of Linux
#[repr(C)]
struct Message {
    name: *mut c_void,
    name_length: u32,
    parts: *mut Part,
    part_count: usize,
    control: *mut c_void,
    control_length: usize,
    flags: c_int,
}

unsafe extern "C" {
    fn sendmsg(socket: c_int, message: *const Message, flags: c_int) -> isize;
    fn recvmsg(socket: c_int, message: *mut Message, flags: c_int) -> isize;
}

/// Sends bytes together with a file and returns how many bytes were sent.
pub fn send(socket: &UnixStream, bytes: &[u8], file: BorrowedFd) -> io::Result<usize> {
    let mut control = [0_u8; (HEAD + 4).next_multiple_of(size_of::<usize>())];
    let word = size_of::<usize>();
    control[..word].copy_from_slice(&(HEAD + 4).to_ne_bytes());
    for (index, value) in [SOL_SOCKET, SCM_RIGHTS, file.as_raw_fd()]
        .iter()
        .enumerate()
    {
        control[word + 4 * index..][..4].copy_from_slice(&value.to_ne_bytes());
    }
    // The system wants whole words.
    let mut words = [0_usize; WORDS];
    for (word, bytes) in words.iter_mut().zip(control.as_chunks().0) {
        *word = usize::from_ne_bytes(*bytes);
    }
    let mut part = Part {
        start: bytes.as_ptr().cast_mut().cast(),
        length: bytes.len(),
    };
    let message = Message {
        name: std::ptr::null_mut(),
        name_length: 0,
        parts: &raw mut part,
        part_count: 1,
        control: words.as_mut_ptr().cast(),
        control_length: control.len(),
        flags: 0,
    };
    loop {
        // SAFETY: all pointers in the message belong to variables that live until the end
        // of this function, with the lengths next to them, and are only read.
        let count = unsafe { sendmsg(socket.as_raw_fd(), &raw const message, 0) };
        if let Ok(count) = usize::try_from(count) {
            return Ok(count);
        }
        let error = io::Error::last_os_error();
        if error.kind() != io::ErrorKind::Interrupted {
            return Err(error);
        }
    }
}

/// Waits for bytes and the files that come with them. No bytes are the end.
pub fn receive(socket: &UnixStream, bytes: &mut [u8]) -> io::Result<(usize, Vec<OwnedFd>)> {
    let mut words = [0_usize; WORDS];
    let mut part = Part {
        start: bytes.as_mut_ptr().cast(),
        length: bytes.len(),
    };
    let mut message = Message {
        name: std::ptr::null_mut(),
        name_length: 0,
        parts: &raw mut part,
        part_count: 1,
        control: words.as_mut_ptr().cast(),
        control_length: size_of_val(&words),
        flags: 0,
    };
    let count = loop {
        // SAFETY: all pointers in the message belong to variables that live until the end
        // of this function, with the lengths next to them, and may be written to.
        let count = unsafe { recvmsg(socket.as_raw_fd(), &raw mut message, CLOSE_ON_EXEC) };
        if let Ok(count) = usize::try_from(count) {
            break count;
        }
        let error = io::Error::last_os_error();
        if error.kind() != io::ErrorKind::Interrupted {
            return Err(error);
        }
    };
    let control: Vec<u8> = words.iter().flat_map(|word| word.to_ne_bytes()).collect();
    let mut rest = &control[..message.control_length.min(control.len())];
    let mut files = Vec::new();
    while let Some((length, after)) = rest.split_first_chunk() {
        let length = usize::from_ne_bytes(*length);
        if length < HEAD || length > rest.len() {
            break;
        }
        let kind: Vec<c_int> = integers(&after[..8]).collect();
        if kind == [SOL_SOCKET, SCM_RIGHTS] {
            for file in integers(&rest[HEAD..length]) {
                // SAFETY: the system has just opened this file for this program, and nothing
                // else knows its number.
                files.push(unsafe { OwnedFd::from_raw_fd(file) });
            }
        }
        rest = rest
            .get(length.next_multiple_of(size_of::<usize>())..)
            .unwrap_or_default();
    }
    Ok((count, files))
}

fn integers(bytes: &[u8]) -> impl Iterator<Item = c_int> {
    let (parts, _) = bytes.as_chunks();
    parts.iter().map(|part| c_int::from_ne_bytes(*part))
}
