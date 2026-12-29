//! Interface binária com o navegador: texto UTF-8 em dois blocos de memória, sem bibliotecas.

use crate::Lab;
use std::cell::RefCell;

#[derive(Default)]
struct Bridge {
    lab: Option<Lab>,
    input: Vec<u8>,
    output: String,
}

thread_local! {
    static BRIDGE: RefCell<Bridge> = RefCell::default();
}

fn with<R>(f: impl FnOnce(&mut Bridge) -> R) -> R {
    BRIDGE.with(|b| f(&mut b.borrow_mut()))
}

/// Reserva `len` bytes para a próxima mensagem e devolve o endereço.
#[no_mangle]
pub extern "C" fn lab_input(len: usize) -> *mut u8 {
    with(|b| {
        b.input.clear();
        b.input.resize(len, 0);
        b.input.as_mut_ptr()
    })
}

/// Endereço da última resposta; o tamanho é o que a chamada devolveu.
#[no_mangle]
pub extern "C" fn lab_output() -> *const u8 {
    with(|b| b.output.as_ptr())
}

/// Bancada nova. Devolve o tamanho do catálogo da prateleira.
#[no_mangle]
pub extern "C" fn lab_reset(seed: u32) -> usize {
    with(|b| {
        let lab = Lab::new(seed as u64);
        b.output = lab.catalog();
        b.lab = Some(lab);
        b.output.len()
    })
}

/// Executa o comando que está no bloco de entrada.
#[no_mangle]
pub extern "C" fn lab_command() -> usize {
    with(|b| {
        let line = String::from_utf8_lossy(&b.input).into_owned();
        b.output = match b.lab.as_mut().map(|l| l.command(&line)) {
            Some(Ok(id)) => format!("{{\"ok\":true,\"id\":{}}}", id.map_or("null".into(), |i| i.to_string())),
            Some(Err(e)) => format!("{{\"ok\":false,\"err\":{}}}", crate::text(&e)),
            None => "{\"ok\":false,\"err\":\"bancada não iniciada\"}".into(),
        };
        b.output.len()
    })
}

#[no_mangle]
pub extern "C" fn lab_advance(dt: f64) {
    with(|b| {
        if let Some(l) = &mut b.lab {
            l.advance(dt);
        }
    })
}

#[no_mangle]
pub extern "C" fn lab_snapshot() -> usize {
    with(|b| {
        b.output = b.lab.as_mut().map_or("null".into(), |l| l.snapshot());
        b.output.len()
    })
}
