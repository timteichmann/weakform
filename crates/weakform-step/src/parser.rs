//! Syntax of the exchange structure (ISO 10303-21).

use std::collections::HashMap;

use crate::StepError;

#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Value {
    /// `$` or `*`
    Unset,
    Number(f64),
    Text(String),
    /// An enumeration value without its dots, such as `T` for `.T.`
    Enumeration(String),
    Reference(u64),
    List(Vec<Value>),
    Typed(String, Vec<Value>),
}

/// One record of an instance. Complex instances consist of several.
#[derive(Clone, Debug)]
pub(crate) struct Record {
    pub name: String,
    pub values: Vec<Value>,
}

pub(crate) type Instances = HashMap<u64, Vec<Record>>;

/// Bounds recursion so that malicious nesting cannot overflow the stack.
const MAX_DEPTH: usize = 64;

struct Parser<'a> {
    text: &'a [u8],
    position: usize,
}

/// Parses all instances in the data sections of a file.
pub(crate) fn parse(text: &[u8]) -> Result<Instances, StepError> {
    let mut parser = Parser { text, position: 0 };
    parser.skip_space();
    if !parser.text[parser.position..].starts_with(b"ISO-10303-21") {
        return Err(StepError::Syntax {
            line: 1,
            message: "this is not a STEP file".to_owned(),
        });
    }
    let mut instances = HashMap::new();
    let mut in_data = false;
    loop {
        parser.skip_space();
        match parser.peek() {
            None => return Err(parser.error("the file ends unexpectedly")),
            Some(b'#') if in_data => {
                let id = parser.reference()?;
                parser.expect(b'=')?;
                parser.skip_space();
                let records = if parser.accept(b'(') {
                    let mut records = Vec::new();
                    while !parser.accept(b')') {
                        records.push(parser.record()?);
                    }
                    records
                } else {
                    vec![parser.record()?]
                };
                parser.expect(b';')?;
                if instances.insert(id, records).is_some() {
                    return Err(parser.error(&format!("#{id} is defined twice")));
                }
            }
            Some(_) => {
                let keyword = parser.name()?;
                match keyword.as_str() {
                    "DATA" => in_data = true,
                    "ENDSEC" => in_data = false,
                    "END-ISO-10303-21" => return Ok(instances),
                    _ => {}
                }
                parser.skip_statement()?;
            }
        }
    }
}

impl Parser<'_> {
    fn error(&self, message: &str) -> StepError {
        let end = self.position.min(self.text.len());
        StepError::Syntax {
            line: 1 + self.text[..end].iter().filter(|&&c| c == b'\n').count(),
            message: message.to_owned(),
        }
    }

    fn peek(&self) -> Option<u8> {
        self.text.get(self.position).copied()
    }

    fn skip_space(&mut self) {
        while let Some(c) = self.peek() {
            if c.is_ascii_whitespace() {
                self.position += 1;
            } else if self.text[self.position..].starts_with(b"/*") {
                let rest = &self.text[self.position + 2..];
                let length = rest.windows(2).position(|pair| pair == b"*/");
                self.position += length.map_or(rest.len() + 2, |length| length + 4);
            } else {
                break;
            }
        }
    }

    fn accept(&mut self, c: u8) -> bool {
        self.skip_space();
        let found = self.peek() == Some(c);
        self.position += usize::from(found);
        found
    }

    fn expect(&mut self, c: u8) -> Result<(), StepError> {
        if self.accept(c) {
            Ok(())
        } else {
            Err(self.error(&format!("expected \"{}\"", c as char)))
        }
    }

    fn take_while(&mut self, accepted: impl Fn(u8) -> bool) -> String {
        let start = self.position;
        while self.peek().is_some_and(&accepted) {
            self.position += 1;
        }
        String::from_utf8_lossy(&self.text[start..self.position]).into_owned()
    }

    fn name(&mut self) -> Result<String, StepError> {
        self.skip_space();
        let name =
            self.take_while(|c| c.is_ascii_alphanumeric() || matches!(c, b'_' | b'-' | b'!'));
        if name.is_empty() {
            return Err(self.error("expected a name"));
        }
        Ok(name.to_ascii_uppercase())
    }

    /// Skips to the end of a statement, respecting strings.
    fn skip_statement(&mut self) -> Result<(), StepError> {
        loop {
            self.skip_space();
            match self.peek() {
                None => return Err(self.error("the file ends unexpectedly")),
                Some(b'\'') => {
                    self.text()?;
                }
                Some(c) => {
                    self.position += 1;
                    if c == b';' {
                        return Ok(());
                    }
                }
            }
        }
    }

    fn reference(&mut self) -> Result<u64, StepError> {
        self.expect(b'#')?;
        self.take_while(|c| c.is_ascii_digit())
            .parse()
            .map_err(|_| self.error("expected an instance number"))
    }

    fn record(&mut self) -> Result<Record, StepError> {
        let name = self.name()?;
        self.expect(b'(')?;
        let values = self.list(0)?;
        Ok(Record { name, values })
    }

    /// Parses values up to and including the closing parenthesis.
    fn list(&mut self, depth: usize) -> Result<Vec<Value>, StepError> {
        if depth > MAX_DEPTH {
            return Err(self.error("lists are nested too deeply"));
        }
        let mut values = Vec::new();
        if self.accept(b')') {
            return Ok(values);
        }
        loop {
            values.push(self.value(depth)?);
            if self.accept(b')') {
                return Ok(values);
            }
            self.expect(b',')?;
        }
    }

    /// Parses a string, in which a quote is written as two quotes.
    fn text(&mut self) -> Result<String, StepError> {
        self.expect(b'\'')?;
        let mut text = String::new();
        loop {
            text += &self.take_while(|c| c != b'\'');
            if self.peek().is_none() {
                return Err(self.error("a string is not closed"));
            }
            self.position += 1;
            if self.peek() != Some(b'\'') {
                return Ok(text);
            }
            self.position += 1;
            text.push('\'');
        }
    }

    fn value(&mut self, depth: usize) -> Result<Value, StepError> {
        self.skip_space();
        match self.peek() {
            Some(b'$' | b'*') => {
                self.position += 1;
                Ok(Value::Unset)
            }
            Some(b'#') => self.reference().map(Value::Reference),
            Some(b'\'') => self.text().map(Value::Text),
            Some(b'(') => {
                self.position += 1;
                self.list(depth + 1).map(Value::List)
            }
            Some(b'.') => {
                self.position += 1;
                let name = self.take_while(|c| c.is_ascii_alphanumeric() || c == b'_');
                self.expect(b'.')?;
                Ok(Value::Enumeration(name))
            }
            Some(b'"') => {
                self.position += 1;
                let digits = self.take_while(|c| c.is_ascii_hexdigit());
                self.expect(b'"')?;
                Ok(Value::Text(digits))
            }
            Some(b'0'..=b'9' | b'+' | b'-') => {
                let number = self.take_while(|c| {
                    c.is_ascii_digit() || matches!(c, b'+' | b'-' | b'.' | b'e' | b'E')
                });
                match number.parse::<f64>() {
                    Ok(value) if value.is_finite() => Ok(Value::Number(value)),
                    _ => Err(self.error(&format!("\"{number}\" is not a valid number"))),
                }
            }
            Some(c) if c.is_ascii_alphabetic() => {
                let name = self.name()?;
                self.expect(b'(')?;
                Ok(Value::Typed(name, self.list(depth + 1)?))
            }
            _ => Err(self.error("expected a value")),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn data(content: &str) -> Result<Instances, StepError> {
        parse(format!("ISO-10303-21;\nHEADER;\nFILE_NAME('a;b');\nENDSEC;\nDATA;\n{content}\nENDSEC;\nEND-ISO-10303-21;\n").as_bytes())
    }

    #[test]
    fn parses_all_kinds_of_values() {
        let instances =
            data("#1 = A('it''s', -1.5E+2, .T., $, *, (#2, 3.), B(4)); /* c; */ #2=(X()Y(1));")
                .unwrap();
        assert_eq!(
            instances[&1][0].values,
            [
                Value::Text("it's".to_owned()),
                Value::Number(-150.0),
                Value::Enumeration("T".to_owned()),
                Value::Unset,
                Value::Unset,
                Value::List(vec![Value::Reference(2), Value::Number(3.0)]),
                Value::Typed("B".to_owned(), vec![Value::Number(4.0)]),
            ]
        );
        let names: Vec<_> = instances[&2].iter().map(|r| r.name.as_str()).collect();
        assert_eq!(names, ["X", "Y"]);
    }

    #[test]
    fn malformed_input_is_an_error() {
        let nested = format!("#1=A({});", "(".repeat(100_000));
        for content in [
            "#1=A(1",
            "#1=A(1 2);",
            "#1=A('x);",
            "#1=A(1);#1=A(2);",
            &nested,
        ] {
            assert!(
                data(content).is_err(),
                "{}",
                &content[..content.len().min(40)]
            );
        }
        assert!(parse(b"solid cube").is_err());
        assert!(parse(b"ISO-10303-21; /*").is_err());
        let error = data("#1=A(\n?);").unwrap_err();
        assert_eq!(error.to_string(), "line 7: expected a value");
    }
}
