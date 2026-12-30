//! Matter in boxes on two computers: the bits of one card, and what is refused by name.

use super::*;
use cases::matter::{a_tree_on_both, cleaning, copied, moves_with, proca, solitonic, users, Kind as Sort};
use crate::point_matter_tests::models::Scalar;
use roemer_core::spacetime::matter::{Matter, Maxwell};

fn no_two_cards() -> bool {
    !crate::gpu_available() || cases::open(2).is_none()
}

/// The matter of `kind`, as the invitation says it.
fn field(kind: &Sort) -> Field {
    Field { name: kind.matter.name().into(), written: kind.matter.written().unwrap() }
}

fn kinds() -> [Sort; 5] {
    [solitonic(), proca(), cleaning(), users(), copied()]
}

/// A tree with fields and time histories, which goes on in other blocks after its first step; with 1 + 1 and 2 + 1 cards.
#[test]
fn a_boson_star_on_two_computers_matches_one_card() {
    if !no_two_cards() {
        on_two(1, None, || a_tree_on_both(&solitonic(), 2, 3));
    }
}

#[test]
fn a_proca_star_on_two_computers_matches_one_card() {
    if !no_two_cards() {
        on_two(1, None, || a_tree_on_both(&proca(), 2, 3));
    }
}

/// The second process has never seen the user's model: it runs the list of operations that the first one sends. A field in two forms: a user's own, and the
/// boson star's written again as a user would.
#[test]
fn a_users_matter_on_two_computers_matches_one_card() {
    if !no_two_cards() {
        on_two(1, None, || [users(), copied()].iter().for_each(|k| a_tree_on_both(k, 2, 3)));
    }
}

/// Boxes that move on the cards of both computers and merge.
#[test]
fn boxes_with_matter_move_and_merge_on_two_computers() {
    if !no_two_cards() {
        on_two(1, None, || [solitonic(), proca(), users()].into_iter().for_each(|k| moves_with(k, 2)));
    }
}

/// Every kind of matter with 1 + 1, 2 + 1 and 1 + 2 cards, the second's cards at random.
#[test]
#[ignore = "long in emulation; run it before a merge"]
fn matter_on_two_computers_matches_one_card_whole_matrix() {
    if no_two_cards() {
        return;
    }
    for (cards, seed) in [(1, Some(21)), (2, Some(22))] {
        on_two(cards, seed, || {
            for kind in kinds() {
                a_tree_on_both(&kind, 3, 1 + cards);
                moves_with(kind, 3);
            }
        });
    }
}

/// What the first computer writes the second one reads, and makes the same programs from it; another parameter gives others.
#[test]
fn matter_arrives_as_it_was_sent() {
    let e = Equations::default();
    let mut seen = Vec::new();
    for kind in kinds() {
        let (sent, nf, mut w) = (field(&kind), Z4C_FIELDS + kind.matter.field_names().len(), Writer::default());
        Field::write(Some(&sent), &mut w);
        println!("{}: {} bytes", kind.name, w.0.len());
        let r = &mut Reader(&w.0);
        let got = Field::read(r, nf).unwrap().unwrap();
        assert!(got == sent && r.0.is_empty());
        assert_eq!(written_source(&got.written), crate::model_source(&*kind.matter).unwrap());
        seen.push(kernels_of(BOXES, Some(&got), nf, &e, None).unwrap());
        let e = Field::read(&mut Reader(&w.0), nf + 1).unwrap_err();
        assert!(e.contains(&format!("'{}'", sent.name)) && e.contains("fields"), "{e}");
    }
    let of = |written| kernels_of(BOXES, Some(&Field { name: String::new(), written }), Z4C_FIELDS + written.fields(), &e, None).unwrap();
    let sigma = |sigma0| Written::ComplexScalarField(Potential::Solitonic { sigma0 });
    assert_eq!(of(sigma(0.2)), seen[0]);
    seen.extend([sigma(0.2f64.next_up()), Written::ProcaField { mu: 1.0, kappa: 1.0f64.next_down() }, Matter::written(&Scalar { m: 0.5f64.next_up() }).unwrap()].map(of));
    let all = seen.len();
    seen.sort();
    seen.dedup();
    assert_eq!(seen.len(), all, "two models with the same programs");
    // Maxwell's field and a vacuum have one source
    assert_eq!(written_source(&Matter::written(&Maxwell).unwrap()), default_z4c_source());
}

/// A model that the other computer does not know, or from which it would make other kernels, is refused by name on both.
#[test]
fn different_matter_is_refused_by_name() {
    if no_two_cards() {
        return;
    }
    let call = |ask: &dyn Fn(&Link) -> String, says: &[&str]| {
        let here = assistant("127.0.0.1");
        let to = here.address().unwrap();
        let second = std::thread::spawn(move || here.one_run(&Cards::default(), Patience::default(), &mut |_| ()));
        let link = greeted(TcpStream::connect(to).unwrap(), &cases::open(1).unwrap()[0]).unwrap();
        for e in [ask(&link), second.join().unwrap().unwrap_err()] {
            println!("{e}");
            assert!(says.iter().all(|s| e.contains(s)), "no {says:?} in: {e}");
        }
    };
    for kind in [solitonic(), proca(), users()] {
        let (matter, nf) = (field(&kind), Z4C_FIELDS + kind.matter.field_names().len());
        let run = Evolves::Boxes { matter: Some(&matter), newrad: false, equations: Equations::default() };
        let other = |link: &Link| invite_as(link, &[], nf, &run, |w, m, nf, e, s| kernels_of(w, m, nf, e, s).map(|h| h ^ 1)).map(|_| ()).unwrap_err();
        call(&other, &["would compile different kernels", &format!("with the matter '{}'", matter.name)]);
        let fewer = |link: &Link| invite_as(link, &[], nf - 1, &run, |_, _, _, _, _| Ok(0)).map(|_| ()).unwrap_err();
        call(&fewer, &[&format!("the matter '{}'", matter.name), "its boxes hold"]);
    }
    let unknown = |link: &Link| {
        let mut w = Writer::default();
        w.int(BOXES).int(Z4C_FIELDS + 1).int(0).int(0);
        write_equations(&mut w, &Equations::default());
        w.int(1).text("dark-matter").text("a-model-of-a-later-version 0 0");
        link.say(Kind::Command, w.0).unwrap();
        link.hear(Kind::Answer, true).unwrap_err()
    };
    call(&unknown, &["only one of the two computers knows the matter 'dark-matter'", "install the same"]);
}
