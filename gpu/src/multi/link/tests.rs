//! N-b and N-d of `plan_multi_gpu.md`, on bare messages between two threads: what is damaged, lost or sent twice is an error on
//! the receiving side, and a side that dies or falls silent ends the other in time. Sockets on 127.0.0.1 only.

use super::*;
use crate::device::open_card;
use std::net::TcpListener;

const QUICK: Patience = Patience { life: Duration::from_millis(100), silence: Duration::from_millis(1500), due: Duration::from_millis(4000) };

fn socket_pair() -> (TcpStream, TcpStream) {
    let l = TcpListener::bind("127.0.0.1:0").unwrap();
    let a = TcpStream::connect(l.local_addr().unwrap()).unwrap();
    (a, l.accept().unwrap().0)
}

/// What a relay does to the messages from the first side.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Relay {
    Pass,
    /// One bit of the third message's values, or of its header.
    Flip { header: bool },
    LeaveOut,
    Twice,
    /// From the third message on nothing goes through, in either direction.
    Stop,
    Close,
}

/// Two links with a relay between them.
fn pair(relay: Relay, patience: Patience) -> Option<(Link, Link)> {
    let ctx = open_card(0).ok()?;
    let ((a, near), (far, b)) = (socket_pair(), socket_pair());
    let stopped = Arc::new(AtomicBool::new(false));
    let (mut from, mut to, stop) = (near.try_clone().unwrap(), far.try_clone().unwrap(), stopped.clone());
    std::thread::spawn(move || {
        let mut count = 0;
        loop {
            let mut h = [0; HEADER];
            if from.read_exact(&mut h).is_err() {
                break;
            }
            let mut v = vec![0; u32::from_le_bytes(h[20..24].try_into().unwrap()) as usize];
            from.read_exact(&mut v).unwrap();
            count += (h[6] != Kind::Life as u8) as usize;
            let third = count == 3 && h[6] != Kind::Life as u8;
            match relay {
                Relay::Flip { header: true } if third => h[17] ^= 4,
                Relay::Flip { header: false } if third => v[5] ^= 64,
                Relay::LeaveOut if third => continue,
                Relay::Twice if third => {
                    to.write_all(&h).and_then(|_| to.write_all(&v)).unwrap();
                }
                Relay::Stop if count >= 3 => stop.store(true, Ordering::Relaxed),
                Relay::Close if count >= 3 => break,
                _ => {}
            }
            if stop.load(Ordering::Relaxed) {
                continue;
            }
            if to.write_all(&h).and_then(|_| to.write_all(&v)).is_err() {
                break;
            }
        }
        let _ = to.shutdown(Shutdown::Both);
        let _ = from.shutdown(Shutdown::Both);
    });
    let (mut back, mut home) = (far, near);
    std::thread::spawn(move || {
        let mut v = [0; 1 << 16];
        while let Ok(n @ 1..) = back.read(&mut v) {
            if !stopped.load(Ordering::Relaxed) && home.write_all(&v[..n]).is_err() {
                break;
            }
        }
        let _ = home.shutdown(Shutdown::Both);
    });
    Some((Link::new(a, ctx.clone(), patience).unwrap(), Link::new(b, ctx, patience).unwrap()))
}

fn numbers(n: usize) -> Vec<f64> {
    (0..n).map(|i| f64::from_bits((i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15))).collect()
}

fn same(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

#[test]
fn checksum_is_crc32c() {
    // RFC 3720, B.4
    assert_eq!(crc32c(0, &[0; 32]), 0x8A91_36AA);
    assert_eq!(crc32c(0, &[0xFF; 32]), 0x62A8_AB43);
    assert_eq!(crc32c(0, b"123456789"), 0xE306_9283);
}

/// Words and values, short and longer than a window, both ways, from and to a card and ordinary memory; NaNs keep their bits.
#[test]
fn messages_arrive() {
    let Some((a, b)) = pair(Relay::Pass, QUICK) else { return };
    let stream = open_card(0).unwrap().default_stream();
    let other = std::thread::spawn(move || {
        let stream = open_card(0).unwrap().default_stream();
        assert_eq!(b.hear(Kind::Command, true).unwrap(), b"begin");
        for n in [1, SLICE + 5, (WINDOW + 1) * SLICE] {
            let tag = Tag::new(What::State, 2, 0);
            let mut to = stream.alloc_zeros::<f64>(n).unwrap();
            b.take(tag, &stream, &mut to.as_view_mut()).unwrap();
            assert!(same(&b.take_values(tag, n).unwrap(), &numbers(n)));
            // back
            b.send(Tag::new(What::Halos, 1, 3), &stream, &to.as_view()).unwrap();
            stream.synchronize().unwrap();
        }
        b.say(Kind::Answer, b"done".to_vec()).unwrap();
        (b.traffic(), b)
    });
    a.say(Kind::Command, b"begin".to_vec()).unwrap();
    let mut values = 0;
    for n in [1, SLICE + 5, (WINDOW + 1) * SLICE] {
        let (v, tag) = (numbers(n), Tag::new(What::State, 2, 0));
        a.give_values(tag, &v).unwrap();
        let card = stream.clone_htod(&v).unwrap();
        a.give(tag, &stream, &card.as_view()).unwrap();
        let mut back = stream.alloc_zeros::<f64>(n).unwrap();
        a.receive(Tag::new(What::Halos, 1, 3), &stream, &mut back.as_view_mut()).unwrap();
        assert!(same(&stream.clone_dtoh(&back).unwrap(), &v));
        values += 3 * 8 * n;
    }
    assert_eq!(a.hear(Kind::Answer, false).unwrap(), b"done");
    let (_, b) = other.join().unwrap();
    assert!(a.traffic().0 + a.traffic().1 > values && a.traffic().0 == b.traffic().1);
}

/// The receiving side ends with an error when the third message is damaged, lost or doubled; and both sides when the cable is cut
/// or passes nothing any more.
#[test]
fn a_bad_connection_is_an_error() {
    for (relay, says) in [
        (Relay::Pass, ""),
        (Relay::Flip { header: false }, "message 2 arrived damaged"),
        (Relay::Flip { header: true }, "damaged (its header"),
        (Relay::LeaveOut, "message 3 came where message 2 was due"),
        (Relay::Twice, "message 2 came where message 3 was due"),
        (Relay::Stop, "nothing came from it for"),
        (Relay::Close, "the connection"),
    ] {
        let Some((a, b)) = pair(relay, QUICK) else { return };
        let tag = Tag::new(What::Halos, 4, 1);
        let start = Instant::now();
        let other = std::thread::spawn(move || {
            let stream = open_card(0).unwrap().default_stream();
            let mut to = stream.alloc_zeros::<f64>(100).unwrap();
            let one = |_| b.receive(tag, &stream, &mut to.as_view_mut()).map(|_| assert!(same(&stream.clone_dtoh(&to).unwrap(), &numbers(100))));
            let out = (0..6).try_for_each(one).and_then(|_| b.say(Kind::Answer, Vec::new()));
            (out, b)
        });
        let stream = open_card(0).unwrap().default_stream();
        let from = stream.clone_htod(&numbers(100)).unwrap();
        let sent = (0..6).try_for_each(|_| a.send(tag, &stream, &from.as_view()).map(|_| ())).and_then(|_| a.hear(Kind::Answer, false).map(|_| ()));
        stream.synchronize().unwrap();
        let (got, b) = other.join().unwrap();
        println!("{relay:?}: {got:?}, {sent:?}, after {:.1} s", start.elapsed().as_secs_f64());
        assert_eq!(got.is_err(), relay != Relay::Pass);
        assert_eq!(sent.is_err(), relay != Relay::Pass);
        if let Err(mut e) = got {
            // (both sides fall silent at once: either may notice first and close)
            if relay == Relay::Stop && !e.contains(says) {
                e = format!("{e}; {}", sent.unwrap_err());
            }
            assert!(e.contains(says) && e.contains("127.0.0.1") && e.contains("the borders of level 5, stage 2"), "{e}");
        }
        drop((a, b));
        assert!(start.elapsed() < Duration::from_secs(8));
    }
}

/// A side that lives but sends nothing, one that says why it stops, and one that is no Roemer.
#[test]
fn a_silent_or_strange_partner_is_an_error() {
    let Some((a, b)) = pair(Relay::Pass, Patience { due: Duration::from_millis(2000), ..QUICK }) else { return };
    let e = a.hear(Kind::Answer, false).unwrap_err();
    assert!(e.contains("it is alive, but nothing came for 2 seconds"), "{e}");
    b.say_failed("card 1: out of memory");
    let e = pair(Relay::Pass, QUICK).map(|(a, b)| {
        b.say_failed("card 1: out of memory");
        a.hear(Kind::Answer, false).unwrap_err()
    });
    assert!(e.unwrap().ends_with("card 1: out of memory"));
    let mut version = Header { kind: Kind::Life, number: 0, tag: 0, bytes: 0, crc: 0 }.encode();
    version[4] += 1;
    for (bytes, says) in [(&b"GET / HTTP/1.1\r\nHost: 127.0.0.1\r\n\r\n"[..], "not from Roemer"), (&version, "install the same Roemer")] {
        let (mut strange, own) = socket_pair();
        let link = Link::new(own, open_card(0).unwrap(), QUICK).unwrap();
        strange.write_all(bytes).unwrap();
        let e = link.hear(Kind::Command, true).unwrap_err();
        assert!(e.contains(says), "{e}");
    }
}
