/// A backbone coordinate and the scalar columns needed during ingestion.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Atom {
    pub x: f32,
    pub y: f32,
    pub z: f32,
    pub b: f32,
    pub occupancy: f32,
}

#[derive(Debug, Clone, Copy)]
pub(crate) enum BackboneAtom {
    N,
    Ca,
    C,
    O,
}

pub(crate) type Backbone = [Option<Atom>; 4];

#[derive(Debug, Default)]
pub(crate) struct Conformers {
    common: Backbone,
    alternate: Vec<(u8, Backbone)>,
}

impl Conformers {
    pub fn insert(&mut self, kind: BackboneAtom, alt: u8, atom: Atom) {
        let slots = if alt == b' ' {
            &mut self.common
        } else {
            let index = self.alternate.iter().position(|(label, _)| *label == alt);
            match index {
                Some(index) => &mut self.alternate[index].1,
                None => &mut self.alternate.push_mut((alt, [None; 4])).1,
            }
        };
        let slot = &mut slots[kind as usize];
        if slot.is_none_or(|previous| atom.occupancy > previous.occupancy) {
            *slot = Some(atom);
        }
    }

    /// Choose one residue conformer by Cα occupancy. Shared atoms fill slots
    /// absent from that conformer. Equal scores prefer the smallest label.
    pub fn select(&self) -> Backbone {
        let ca = BackboneAtom::Ca as usize;
        let chosen = self
            .alternate
            .iter()
            .filter(|(_, atoms)| atoms[ca].is_some() || self.common[ca].is_some())
            .max_by(|(l_label, l_atoms), (r_label, r_atoms)| {
                let score = |atoms: &Backbone| {
                    atoms[ca].map(|a| a.occupancy).unwrap_or_else(|| {
                        let present = atoms.iter().flatten();
                        let count = present.clone().count().max(1);
                        present.map(|a| a.occupancy).sum::<f32>() / count as f32
                    })
                };
                score(l_atoms)
                    .total_cmp(&score(r_atoms))
                    .then_with(|| r_label.cmp(l_label))
            });
        match chosen {
            Some((_, atoms)) => std::array::from_fn(|i| self.common[i].or(atoms[i])),
            None => self.common,
        }
    }
}
