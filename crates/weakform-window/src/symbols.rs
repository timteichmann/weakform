//! Characters behind the names and numbers of keys in the X Window System.
//!
//! Wayland describes keyboards by names and the X Window System by numbers. Most names are
//! put together from a letter and its accent, or from an alphabet and a letter. Most numbers
//! are those of old character sets with one byte, in front of which is the one of the set.

use std::collections::HashMap;
use std::sync::LazyLock;

/// What is neither a letter nor in [`NUMBERED`] with a number that follows a rule: names,
/// the character and its number, which is 0 if it is that of the character.
const SIGNS: &str = "\
    exclam ! 0;quotedbl \" 0;numbersign # 0;dollar $ 0;percent % 0;ampersand & 0;
    apostrophe,quoteright ' 0;parenleft ( 0;parenright ) 0;asterisk * 0;plus + 0;comma , 0;
    minus - 0;period . 0;slash / 0;colon : 0;less < 0;equal = 0;greater > 0;
    question ? 0;at @ 0;bracketleft [ 0;backslash \\ 0;bracketright ] 0;asciicircum ^ 0;
    underscore _ 0;grave,quoteleft ` 0;braceleft { 0;bar | 0;braceright } 0;asciitilde ~ 0;
    exclamdown ¡ 0;cent ¢ 0;sterling £ 0;currency ¤ 0;yen ¥ 0;brokenbar ¦ 0;section § 0;
    diaeresis ¨ 0;copyright © 0;ordfeminine ª 0;guillemotleft,guillemetleft « 0;notsign ¬ 0;
    registered ® 0;macron ¯ 0;degree ° 0;plusminus ± 0;twosuperior ² 0;threesuperior ³ 0;
    acute ´ 0;mu µ 0;paragraph ¶ 0;periodcentered · 0;cedilla ¸ 0;onesuperior ¹ 0;
    masculine,ordmasculine º 0;guillemotright,guillemetright » 0;onequarter ¼ 0;onehalf ½ 0;
    threequarters ¾ 0;questiondown ¿ 0;multiply × 0;division ÷ 0;
    breve ˘ 0;ogonek ˛ 0;caron ˇ 0;doubleacute ˝ 0;abovedot ˙ 0;numerosign № 0;
    EuroSign € 0;overline ‾ 47e;
    lessthanequal ≤ 8bc;notequal ≠ 8bd;greaterthanequal ≥ 8be;integral ∫ 8bf;
    therefore ∴ 8c0;variation ∝ 8c1;infinity ∞ 8c2;nabla ∇ 8c5;approximate ∼ 8c8;
    similarequal ≃ 8c9;ifonlyif ⇔ 8cd;implies ⇒ 8ce;identical ≡ 8cf;radical √ 8d6;
    includedin ⊂ 8da;includes ⊃ 8db;intersection ∩ 8dc;union ∪ 8dd;logicaland ∧ 8de;
    logicalor ∨ 8df;partialderivative ∂ 8ef;function ƒ 8f6;leftarrow ← 8fb;uparrow ↑ 8fc;
    rightarrow → 8fd;downarrow ↓ 8fe;emptyset ∅ 0;elementof ∈ 0;squareroot √ 0;
    cuberoot ∛ 0;approxeq ≈ 0;partdifferential ∂ 0;because ∵ 0;enfilledcircbullet • ae6;
    NairaSign ₦ 0;RupeeSign ₨ 0;WonSign ₩ 0;NewSheqelSign ₪ 0;DongSign ₫ 0;
    emdash — aa9;endash – aaa;ellipsis … aae;onethird ⅓ ab0;twothirds ⅔ ab1;oneeighth ⅛ ac3;
    threeeighths ⅜ ac4;fiveeighths ⅝ ac5;seveneighths ⅞ ac6;trademark ™ ac9;
    leftsinglequotemark ‘ ad0;rightsinglequotemark ’ ad1;leftdoublequotemark “ ad2;
    rightdoublequotemark ” ad3;permille ‰ ad5;minutes ′ ad6;seconds ″ ad7;dagger † af1;
    doubledagger ‡ af2;singlelowquotemark ‚ afd;doublelowquotemark „ afe;
    leftsingleanglequotemark ‹ 0;rightsingleanglequotemark › 0;zerosuperior ⁰ 0;
    foursuperior ⁴ 0;fivesuperior ⁵ 0;sixsuperior ⁶ 0;sevensuperior ⁷ 0;eightsuperior ⁸ 0;
    ninesuperior ⁹ 0;zerosubscript ₀ 0;onesubscript ₁ 0;twosubscript ₂ 0;threesubscript ₃ 0;
    foursubscript ₄ 0;fivesubscript ₅ 0;sixsubscript ₆ 0;sevensubscript ₇ 0;
    eightsubscript ₈ 0;ninesubscript ₉ 0";

/// Small letters, each followed by the one with the accent. The names of capital ones begin
/// with a capital letter.
const ACCENTS: &str = "\
    grave aàeèiìoòuùwẁyỳ;acute aáeéiíoóuúyýcćlĺnńrŕsśwẃzź;circumflex aâeêiîoôuûcĉgĝhĥjĵsŝwŵyŷ;
    tilde aãeẽiĩnñoõuũyỹ;diaeresis aäeëiïoöuüwẅyÿ;ring aåuů;cedilla cçgģkķlļnņrŗsştţ;
    caron aǎcčdďeěgǧiǐlľnňoǒrřsštťuǔzž;ogonek aąeęiįoǫuų;abovedot bḃcċdḋeėfḟgġmṁpṗsṡtṫxẋzż;
    belowdot aạeẹiịlḷoọuụyỵ;hook aảeẻiỉoỏuủyỷ;macron aāeēiīoōuū;breve aăgğiĭoŏuŭ;
    doubleacute oőuű;stroke dđhħlłzƶ;slash oøtŧ;horn oơuư;barred oɵ;circumflexacute aấeếoố;
    circumflexgrave aầeềoồ;circumflexhook aẩeểoổ;circumflextilde aẫeễoỗ;
    circumflexbelowdot aậeệoộ;breveacute aắ;brevegrave aằ;brevehook aẳ;brevetilde aẵ;
    brevebelowdot aặ;hornacute oớuứ;horngrave oờuừ;hornhook oởuử;horntilde oỡuữ;
    hornbelowdot oợuự";

/// Letters whose names follow no rule.
const LETTERS: &str = "\
    ae æ;AE Æ;oe œ;OE Œ;eth ð;ETH Ð;Eth Ð;thorn þ;THORN Þ;Thorn Þ;ssharp ß;SSHARP ẞ;kra ĸ;
    eng ŋ;ENG Ŋ;ooblique ø;Ooblique Ø;idotless ı;Iabovedot İ;schwa ə;SCHWA Ə;ezh ʒ;EZH Ʒ;
    Greek_finalsmallsigma ς;Greek_accentdieresis ΅;Greek_horizbar ―";

/// Alphabets with small letters. In the names of capital ones, everything up to a point is
/// written in capital letters.
const ALPHABETS: &str = "\
    Greek_ alpha.α beta.β gamma.γ delta.δ epsilon.ε zeta.ζ eta.η theta.θ iota.ι kappa.κ
    lamda.λ lambda.λ mu.μ nu.ν xi.ξ omicron.ο pi.π rho.ρ sigma.σ tau.τ upsilon.υ phi.φ chi.χ
    psi.ψ omega.ω alpha.accent.ά epsilon.accent.έ eta.accent.ή iota.accent.ί
    iota.dieresis.ϊ omicron.accent.ό upsilon.accent.ύ upsilon.dieresis.ϋ omega.accent.ώ
    iota.accentdieresis.ΐ upsilon.accentdieresis.ΰ;
    Cyrillic_ a.а be.б ve.в ghe.г de.д ie.е io.ё zhe.ж ze.з i.и shorti.й ka.к el.л em.м en.н
    o.о pe.п er.р es.с te.т u.у ef.ф ha.х tse.ц che.ч sha.ш shcha.щ hardsign.ъ yeru.ы
    softsign.ь e.э yu.ю ya.я je.ј lje.љ nje.њ dzhe.џ ghe._bar.ғ zhe._descender.җ
    ka._descender.қ ka._vertstroke.ҝ en._descender.ң u._straight.ү u._straight_bar.ұ
    ha._descender.ҳ che._descender.ҷ che._vertstroke.ҹ shha.һ schwa.ә i._macron.ӣ o._bar.ө
    u._macron.ӯ;
    Serbian_ dje.ђ tshe.ћ;
    Macedonia_ gje.ѓ dse.ѕ kje.ќ;
    Ukrainian_ ie.є i.і yi.ї ghe_with_upturn.ґ;
    Byelorussian_ shortu.ў;
    Armenian_ ayb.ա ben.բ gim.գ da.դ yech.ե za.զ e.է at.ը to.թ zhe.ժ ini.ի lyun.լ khe.խ
    tsa.ծ ken.կ ho.հ dza.ձ ghat.ղ tche.ճ men.մ hi.յ nu.ն sha.շ vo.ո cha.չ pe.պ je.ջ ra.ռ
    se.ս vev.վ tyun.տ re.ր tso.ց vyun.ւ pyur.փ ke.ք o.օ fe.ֆ;
    Georgian_ an.ა ban.ბ gan.გ don.დ en.ე vin.ვ zen.ზ tan.თ in.ი kan.კ las.ლ man.მ nar.ნ on.ო
    par.პ zhar.ჟ rae.რ san.ს tar.ტ un.უ phar.ფ khar.ქ ghan.ღ qar.ყ shin.შ chin.ჩ can.ც jil.ძ
    cil.წ char.ჭ xan.ხ jhan.ჯ hae.ჰ he.ჱ hie.ჲ we.ჳ har.ჴ hoe.ჵ fi.ჶ";

/// Old character sets: the first number and the characters that follow, with spaces where
/// there is none. These are parts 2, 3 and 4 of ISO 8859, an order of Cyrillic letters by
/// their sound, and Greek ones.
const NUMBERED: [(u32, &str); 5] = [
    (
        0x1a1,
        "Ą˘Ł¤ĽŚ§¨ŠŞŤŹ ŽŻ°ą˛ł´ľśˇ¸šşťź˝žżŔÁÂĂÄĹĆÇČÉĘËĚÍÎĎĐŃŇÓÔŐÖ×ŘŮÚŰÜÝŢßŕáâăäĺćçčéęëěíîďđńňóôőö÷řůúűüýţ˙",
    ),
    (
        0x2a1,
        "Ħ˘£¤ Ĥ§¨İŞĞĴ  Ż°ħ²³´µĥ·¸ışğĵ½ żÀÁÂ ÄĊĈÇÈÉÊËÌÍÎÏ ÑÒÓÔĠÖ×ĜÙÚÛÜŬŜßàáâ äċĉçèéêëìíîï ñòóôġö÷ĝùúûüŭŝ˙",
    ),
    (
        0x3a1,
        "ĄĸŖ¤ĨĻ§¨ŠĒĢŦ Ž¯°ą˛ŗ´ĩļˇ¸šēģŧŊžŋĀÁÂÃÄÅÆĮČÉĘËĖÍÎĪĐŅŌĶÔÕÖ×ØŲÚÛÜŨŪßāáâãäåæįčéęëėíîīđņōķôõö÷øųúûüũū˙",
    ),
    (
        0x6a1,
        "ђѓёєѕіїјљњћќґўџ№ЂЃЁЄЅІЇЈЉЊЋЌҐЎЏюабцдефгхийклмнопярстужвьызшэщчъЮАБЦДЕФГХИЙКЛМНОПЯРСТУЖВЬЫЗШЭЩЧЪ",
    ),
    (
        0x7a1,
        "ΆΈΉΊΪ ΌΎΫ Ώ  ΅― άέήίϊΐόύϋΰώ     ΑΒΓΔΕΖΗΘΙΚΛΜΝΞΟΠΡΣ ΤΥΦΧΨΩ       αβγδεζηθικλμνξοπρσςτυφχψω",
    ),
];

/// The capital letter, if it is a single one.
fn upper(letter: char) -> Option<char> {
    let mut capital = letter.to_uppercase();
    let first = capital.next().filter(|capital| *capital != letter);
    first.filter(|_| capital.next().is_none())
}

fn parts(text: &str) -> impl Iterator<Item = &str> {
    text.split(';').map(str::trim)
}

fn read_signs() -> impl Iterator<Item = (&'static str, char, u32)> {
    parts(SIGNS).map(|part| {
        let mut words = part.split(' ');
        let mut next = || words.next().expect("names, a character and a number");
        let (names, sign, number) = (next(), next(), next());
        let sign = sign.chars().next().expect("a character");
        let number = u32::from_str_radix(number, 16).expect("a number");
        (names, sign, number)
    })
}

static NAMES: LazyLock<HashMap<String, char>> = LazyLock::new(|| {
    let mut all = HashMap::from([
        ("space".to_owned(), ' '),
        ("semicolon".to_owned(), ';'),
        ("nobreakspace".to_owned(), '\u{a0}'),
        ("hyphen".to_owned(), '\u{ad}'),
        ("combining_grave".to_owned(), '\u{300}'),
        ("combining_acute".to_owned(), '\u{301}'),
        ("combining_tilde".to_owned(), '\u{303}'),
        ("combining_hook".to_owned(), '\u{309}'),
        ("combining_belowdot".to_owned(), '\u{323}'),
    ]);
    for (names, sign, _) in read_signs() {
        all.extend(names.split(',').map(|name| (name.to_owned(), sign)));
    }
    for (name, letters) in parts(ACCENTS).filter_map(|part| part.split_once(' ')) {
        let letters: Vec<char> = letters.chars().collect();
        for pair in letters.as_chunks().0 {
            let [plain, letter]: [char; 2] = *pair;
            all.insert(format!("{plain}{name}"), letter);
            if let Some(capital) = upper(letter) {
                all.insert(format!("{}{name}", plain.to_ascii_uppercase()), capital);
            }
        }
    }
    for (name, letter) in parts(LETTERS).filter_map(|part| part.split_once(' ')) {
        all.extend(letter.chars().map(|letter| (name.to_owned(), letter)));
    }
    for part in parts(ALPHABETS) {
        let mut words = part.split_whitespace();
        let alphabet = words.next().unwrap_or_default();
        for (name, letter) in words.filter_map(|word| word.rsplit_once('.')) {
            let (first, rest) = name.split_once('.').unwrap_or((name, ""));
            let letter = letter.chars().next().expect("a letter");
            all.insert(format!("{alphabet}{first}{rest}"), letter);
            // Georgian has no capital letters on keyboards.
            if let Some(capital) = upper(letter).filter(|_| alphabet != "Georgian_") {
                all.insert(format!("{alphabet}{}{rest}", first.to_uppercase()), capital);
            }
        }
    }
    all
});

static NUMBERS: LazyLock<HashMap<u32, char>> = LazyLock::new(|| {
    let mut all: HashMap<u32, char> = (read_signs().filter(|(_, _, number)| *number != 0))
        .map(|(_, sign, number)| (number, sign))
        .collect();
    for (first, characters) in NUMBERED {
        let numbered = (first..).zip(characters.chars());
        all.extend(numbered.filter(|(_, character)| *character != ' '));
    }
    // Three letters that were added to the first set.
    all.extend([(0x13bc, 'Œ'), (0x13bd, 'œ'), (0x13be, 'Ÿ')]);
    all
});

/// The character with a name, if it is not the name itself.
pub fn named(name: &str) -> Option<char> {
    NAMES.get(name).copied()
}

/// The character with a number of an old character set.
pub fn numbered(number: u32) -> Option<char> {
    match number {
        // Currencies
        0x20a0..=0x20cf => char::from_u32(number),
        _ => NUMBERS.get(&number).copied(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_are_put_together() {
        let names = [
            ("exclam", '!'),
            ("Aogonek", 'Ą'),
            ("ydiaeresis", 'ÿ'),
            ("Ydiaeresis", 'Ÿ'),
            ("ocircumflexgrave", 'ồ'),
            ("Dstroke", 'Đ'),
            ("AE", 'Æ'),
            ("Greek_OMEGAaccent", 'Ώ'),
            ("Cyrillic_SHORTI", 'Й'),
            ("Cyrillic_KA_descender", 'Қ'),
            ("Ukrainian_GHE_WITH_UPTURN", 'Ґ'),
            ("Georgian_an", 'ა'),
        ];
        for (name, character) in names {
            assert_eq!(named(name), Some(character), "{name}");
        }
        assert_eq!(named("Shift_L"), None);
    }

    #[test]
    fn numbers_follow_character_sets() {
        let numbers = [
            (0x1b1, 'ą'),
            (0x1ff, '˙'),
            (0x2fe, 'ŝ'),
            (0x3fe, 'ū'),
            (0x6c1, 'а'),
            (0x6ff, 'Ъ'),
            (0x7d9, 'Ω'),
            (0x7f9, 'ω'),
            (0x8bc, '≤'),
            (0x20ac, '€'),
        ];
        for (number, character) in numbers {
            assert_eq!(numbered(number), Some(character), "{number:x}");
        }
        // Every set ends where it should, so that no character is missing.
        for (first, characters) in NUMBERED {
            let last = if first == 0x7a1 { 0x7f9 } else { first | 0xff };
            assert_eq!(first + characters.chars().count() as u32 - 1, last);
        }
        assert_eq!(numbered(0xff08), None);
    }
}
