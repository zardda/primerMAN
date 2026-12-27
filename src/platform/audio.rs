use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Arc};
use std::thread;

#[derive(Debug)]
enum AudioCmd {
    SpeakSequence {
        letters: Vec<char>,
        waves_dir: PathBuf,
    },
    SpeakLetter {
        letter: char,
        waves_dir: PathBuf,
    },
    Stop,
}

#[derive(Clone)]
pub struct VoiceSpeaker {
    tx: mpsc::Sender<AudioCmd>,
    cancel: Arc<AtomicBool>,
    speaking: Arc<AtomicBool>,
}

impl Default for VoiceSpeaker {
    fn default() -> Self {
        Self::new()
    }
}

impl VoiceSpeaker {
    pub fn new() -> Self {
        let (tx, rx) = mpsc::channel::<AudioCmd>();
        let cancel = Arc::new(AtomicBool::new(false));
        let speaking = Arc::new(AtomicBool::new(false));
        let cancel_bg = cancel.clone();
        let speaking_bg = speaking.clone();

        thread::spawn(move || {
            while let Ok(cmd) = rx.recv() {
                match cmd {
                    AudioCmd::Stop => {
                        cancel_bg.store(true, Ordering::SeqCst);
                        stop_playback();
                        speaking_bg.store(false, Ordering::SeqCst);
                    }
                    AudioCmd::SpeakLetter { letter, waves_dir } => {
                        let u = letter.to_ascii_uppercase();
                        if u.is_ascii_alphabetic() {
                            let wav = waves_dir.join(format!("{}.wav", u));
                            if wav.exists() {
                                play_wav_sync(&wav);
                            }
                        }
                    }
                    AudioCmd::SpeakSequence { letters, waves_dir } => {
                        cancel_bg.store(false, Ordering::SeqCst);
                        speaking_bg.store(true, Ordering::SeqCst);
                        for ch in letters {
                            if cancel_bg.load(Ordering::SeqCst) {
                                break;
                            }
                            let u = ch.to_ascii_uppercase();
                            if !u.is_ascii_alphabetic() {
                                continue;
                            }
                            let wav = waves_dir.join(format!("{}.wav", u));
                            if wav.exists() {
                                play_wav_sync(&wav);
                            }
                        }
                        speaking_bg.store(false, Ordering::SeqCst);
                    }
                }
            }
        });

        Self {
            tx,
            cancel,
            speaking,
        }
    }

    pub fn is_speaking(&self) -> bool {
        self.speaking.load(Ordering::SeqCst)
    }

    pub fn speak_sequence(&self, seq: &str, waves_dir: &str) -> Result<(), String> {
        let dir = PathBuf::from(waves_dir);
        if waves_dir.is_empty() || !dir.exists() {
            return Err("Voice waves directory not found. Configure it in Preferences.".to_string());
        }
        self.stop();
        let letters: Vec<char> = seq.chars().filter(|c| c.is_ascii_alphabetic()).collect();
        let _ = self.tx.send(AudioCmd::SpeakSequence {
            letters,
            waves_dir: dir,
        });
        Ok(())
    }

    pub fn speak_letter(&self, ch: char, waves_dir: &str) {
        if waves_dir.is_empty() {
            return;
        }
        let dir = PathBuf::from(waves_dir);
        if !dir.exists() {
            return;
        }
        let _ = self.tx.send(AudioCmd::SpeakLetter {
            letter: ch,
            waves_dir: dir,
        });
    }

    pub fn stop(&self) {
        self.cancel.store(true, Ordering::SeqCst);
        stop_playback();
        let _ = self.tx.send(AudioCmd::Stop);
    }
}

#[cfg(windows)]
fn play_wav_sync(path: &std::path::Path) {
    use std::ffi::OsStr;
    use std::os::windows::ffi::OsStrExt;
    #[link(name = "winmm")]
    extern "system" {
        fn PlaySoundW(
            psz_sound: *const u16,
            hmod: *mut core::ffi::c_void,
            fdw_sound: u32,
        ) -> i32;
    }
    const SND_FILENAME: u32 = 0x0002_0000;
    const SND_SYNC: u32 = 0x0000_0000;
    let wide: Vec<u16> = OsStr::new(path)
        .encode_wide()
        .chain(std::iter::once(0))
        .collect();
    unsafe {
        PlaySoundW(wide.as_ptr(), core::ptr::null_mut(), SND_FILENAME | SND_SYNC);
    }
}

#[cfg(windows)]
fn stop_playback() {
    #[link(name = "winmm")]
    extern "system" {
        fn PlaySoundW(
            psz_sound: *const u16,
            hmod: *mut core::ffi::c_void,
            fdw_sound: u32,
        ) -> i32;
    }
    unsafe {
        PlaySoundW(core::ptr::null(), core::ptr::null_mut(), 0);
    }
}

#[cfg(not(windows))]
fn play_wav_sync(_path: &std::path::Path) {}

#[cfg(not(windows))]
fn stop_playback() {}
