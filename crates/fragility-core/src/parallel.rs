//! Paralelismo determinista sobre la cartera, solo con `std`.
//!
//! El trabajo pesado de fragility (curvas de peligro por activo, Event Loss
//! Table) es vergonzosamente paralelo POR ACTIVO: cada activo tiene su propia
//! curva de peligro y aporta su pérdida a los mismos eventos. Se reparte la
//! cartera en tantos trozos como núcleos, cada hilo procesa su trozo y los
//! resultados se combinan **en orden de trozo**.
//!
//! Determinismo: combinar siempre en orden de índice de trozo, con el mismo
//! particionado (que solo depende de `len` y del número de hilos), da un
//! resultado bit a bit idéntico independiente de cómo el SO agende los hilos.
//! ⚠ El número de hilos SÍ cambia el orden de sumas de punto flotante — dos
//! máquinas con distinto `available_parallelism` pueden diferir en el último
//! bit. Para reproducibilidad exacta entre máquinas, fijar `FRAGILITY_THREADS`.

use std::thread;

/// Número de hilos: `FRAGILITY_THREADS` si está seteada (para reproducibilidad
/// exacta entre máquinas), si no `available_parallelism`.
pub fn threads() -> usize {
    std::env::var("FRAGILITY_THREADS")
        .ok()
        .and_then(|v| v.parse::<usize>().ok())
        .filter(|&n| n > 0)
        .unwrap_or_else(|| thread::available_parallelism().map(|n| n.get()).unwrap_or(1))
}

/// Particiona `0..len` en trozos contiguos (a lo más `nthreads`, ninguno
/// vacío). Solo depende de `len` y `nthreads` — la base del determinismo.
fn chunks(len: usize, nthreads: usize) -> Vec<(usize, usize)> {
    if len == 0 {
        return Vec::new();
    }
    let n = nthreads.clamp(1, len);
    let base = len / n;
    let rem = len % n;
    let mut out = Vec::with_capacity(n);
    let mut start = 0;
    for i in 0..n {
        let size = base + usize::from(i < rem);
        out.push((start, start + size));
        start += size;
    }
    out
}

/// Aplica `f` a cada trozo contiguo de `items` en paralelo y devuelve los
/// resultados **en orden de trozo**. `f` recibe el sub-slice.
///
/// Con un solo trozo (cartera chica o `FRAGILITY_THREADS=1`) corre en línea,
/// sin lanzar hilos.
pub fn map_chunks<T, R, F>(items: &[T], f: F) -> Vec<R>
where
    T: Sync,
    R: Send,
    F: Fn(&[T]) -> R + Sync,
{
    let ranges = chunks(items.len(), threads());
    if ranges.len() <= 1 {
        return ranges.into_iter().map(|(a, b)| f(&items[a..b])).collect();
    }
    thread::scope(|scope| {
        let handles: Vec<_> = ranges
            .iter()
            .map(|&(a, b)| {
                let f = &f;
                scope.spawn(move || f(&items[a..b]))
            })
            .collect();
        handles.into_iter().map(|h| h.join().expect("hilo de trabajo sin pánico")).collect()
    })
}

/// Suma elemento a elemento los vectores parciales **en orden**, para que el
/// resultado no dependa del agendamiento de hilos.
pub fn sum_in_order(parts: Vec<Vec<f64>>) -> Vec<f64> {
    let mut it = parts.into_iter();
    let mut acc = match it.next() {
        Some(v) => v,
        None => return Vec::new(),
    };
    for part in it {
        debug_assert_eq!(acc.len(), part.len(), "vectores parciales de distinto largo");
        for (a, b) in acc.iter_mut().zip(part) {
            *a += b;
        }
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chunks_partition_exactly_and_evenly() {
        for (len, n) in [(0, 4), (1, 4), (7, 3), (16, 16), (5, 16), (100, 7)] {
            let cs = chunks(len, n);
            if len == 0 {
                assert!(cs.is_empty());
                continue;
            }
            assert_eq!(cs[0].0, 0);
            assert_eq!(cs.last().unwrap().1, len);
            for w in cs.windows(2) {
                assert_eq!(w[0].1, w[1].0, "trozos no contiguos: {cs:?}");
            }
            assert!(cs.iter().all(|&(a, b)| b > a), "trozo vacío: {cs:?}");
            // reparto balanceado: a lo más 1 de diferencia
            let sizes: Vec<usize> = cs.iter().map(|&(a, b)| b - a).collect();
            assert!(sizes.iter().max().unwrap() - sizes.iter().min().unwrap() <= 1);
        }
    }

    #[test]
    fn map_chunks_preserves_order_and_covers_everything() {
        let items: Vec<usize> = (0..1000).collect();
        let parts = map_chunks(&items, |c| c.to_vec());
        let flat: Vec<usize> = parts.into_iter().flatten().collect();
        assert_eq!(flat, items, "el orden de trozos no se preservó");
    }

    #[test]
    fn sum_in_order_adds_elementwise() {
        let parts = vec![vec![1.0, 2.0], vec![0.5, 0.5], vec![0.0, 1.0]];
        assert_eq!(sum_in_order(parts), vec![1.5, 3.5]);
        assert_eq!(sum_in_order(Vec::new()), Vec::<f64>::new());
    }
}
