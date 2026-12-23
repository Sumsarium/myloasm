//! Map from node id to node for graphs whose ids are small integers.
//!
//! It behaves like a `BTreeMap<NodeIndex, V>` (same iteration order, same serialized form) but is
//! a plain array of boxed nodes. Lookups are a single index, and rebuilding a graph moves
//! pointers instead of whole nodes.

use crate::types::NodeIndex;
use rayon::prelude::*;
use serde::de::{MapAccess, Visitor};
use serde::ser::SerializeMap;
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use std::ops::Index;

#[derive(Debug, Clone)]
pub struct NodeTable<V> {
    /// Slot `i` holds the node with id `i`. The id is stored so that iterators can lend it.
    slots: Vec<(NodeIndex, Option<Box<V>>)>,
    len: usize,
}

impl<V> Default for NodeTable<V> {
    fn default() -> Self {
        NodeTable {
            slots: Vec::new(),
            len: 0,
        }
    }
}

impl<V> NodeTable<V> {
    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// All ids are smaller than this.
    pub fn id_bound(&self) -> usize {
        self.slots.len()
    }

    #[inline]
    pub fn get(&self, id: &NodeIndex) -> Option<&V> {
        self.slots.get(*id)?.1.as_deref()
    }

    #[inline]
    pub fn get_mut(&mut self, id: &NodeIndex) -> Option<&mut V> {
        self.slots.get_mut(*id)?.1.as_deref_mut()
    }

    pub fn contains_key(&self, id: &NodeIndex) -> bool {
        self.get(id).is_some()
    }

    pub fn insert(&mut self, id: NodeIndex, node: V) -> Option<V> {
        while self.slots.len() <= id {
            self.slots.push((self.slots.len(), None));
        }
        let previous = self.slots[id].1.replace(Box::new(node));
        self.len += previous.is_none() as usize;
        previous.map(|node| *node)
    }

    pub fn get_or_insert_default(&mut self, id: NodeIndex) -> &mut V
    where
        V: Default,
    {
        if !self.contains_key(&id) {
            self.insert(id, V::default());
        }
        self.get_mut(&id).unwrap()
    }

    pub fn remove(&mut self, id: &NodeIndex) -> Option<V> {
        self.take(*id).map(|node| *node)
    }

    /// Removes a node without moving it.
    pub fn take(&mut self, id: NodeIndex) -> Option<Box<V>> {
        let node = self.slots.get_mut(id)?.1.take();
        self.len -= node.is_some() as usize;
        node
    }

    pub fn iter(&self) -> impl Iterator<Item = (&NodeIndex, &V)> {
        self.slots
            .iter()
            .filter_map(|(id, node)| Some((id, node.as_deref()?)))
    }

    pub fn iter_mut(&mut self) -> impl Iterator<Item = (&NodeIndex, &mut V)> {
        self.slots
            .iter_mut()
            .filter_map(|(id, node)| Some((&*id, node.as_deref_mut()?)))
    }

    pub fn keys(&self) -> impl Iterator<Item = &NodeIndex> {
        self.slots
            .iter()
            .filter(|(_, node)| node.is_some())
            .map(|(id, _)| id)
    }

    pub fn values(&self) -> impl Iterator<Item = &V> {
        self.iter().map(|(_, node)| node)
    }

    pub fn values_mut(&mut self) -> impl Iterator<Item = &mut V> {
        self.iter_mut().map(|(_, node)| node)
    }
}

impl<V: Sync> NodeTable<V> {
    pub fn par_iter(&self) -> impl ParallelIterator<Item = (&NodeIndex, &V)> {
        self.slots
            .par_iter()
            .filter_map(|(id, node)| Some((id, node.as_deref()?)))
    }
}

impl<V: Send> NodeTable<V> {
    pub fn par_iter_mut(&mut self) -> impl ParallelIterator<Item = (&NodeIndex, &mut V)> {
        self.slots
            .par_iter_mut()
            .filter_map(|(id, node)| Some((&*id, node.as_deref_mut()?)))
    }
}

/// Numbers the nodes in order.
impl<V> From<Vec<Box<V>>> for NodeTable<V> {
    fn from(nodes: Vec<Box<V>>) -> Self {
        NodeTable {
            len: nodes.len(),
            slots: nodes.into_iter().map(Some).enumerate().collect(),
        }
    }
}

impl<V> Index<&NodeIndex> for NodeTable<V> {
    type Output = V;
    #[inline]
    fn index(&self, id: &NodeIndex) -> &V {
        self.get(id).expect("no node with this id")
    }
}

type Slot<V> = (NodeIndex, Option<Box<V>>);

impl<V> IntoIterator for NodeTable<V> {
    type Item = (NodeIndex, V);
    type IntoIter = std::iter::FilterMap<
        std::vec::IntoIter<Slot<V>>,
        fn(Slot<V>) -> Option<(NodeIndex, V)>,
    >;
    fn into_iter(self) -> Self::IntoIter {
        self.slots
            .into_iter()
            .filter_map(|(id, node)| Some((id, *node?)))
    }
}

impl<V: Serialize> Serialize for NodeTable<V> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut map = serializer.serialize_map(Some(self.len))?;
        for (id, node) in self.iter() {
            map.serialize_entry(id, node)?;
        }
        map.end()
    }
}

impl<'de, V: Deserialize<'de>> Deserialize<'de> for NodeTable<V> {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct TableVisitor<V>(std::marker::PhantomData<V>);
        impl<'de, V: Deserialize<'de>> Visitor<'de> for TableVisitor<V> {
            type Value = NodeTable<V>;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("a map from node ids to nodes")
            }
            fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Self::Value, A::Error> {
                let mut table = NodeTable::default();
                while let Some((id, node)) = map.next_entry()? {
                    table.insert(id, node);
                }
                Ok(table)
            }
        }
        deserializer.deserialize_map(TableVisitor(std::marker::PhantomData))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    #[test]
    fn behaves_like_btreemap() {
        let mut s = 5u64;
        let mut rand = |n: u64| {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 33) % n
        };
        let mut table = NodeTable::default();
        let mut map = BTreeMap::new();
        for _ in 0..5000 {
            let id = rand(400) as usize;
            if rand(3) == 0 {
                assert_eq!(table.remove(&id), map.remove(&id));
            } else {
                let value = rand(1000);
                assert_eq!(table.insert(id, value), map.insert(id, value));
            }
            assert_eq!(table.len(), map.len());
            assert_eq!(table.get(&id), map.get(&id));
        }
        assert!(table.iter().eq(map.iter()));
        assert!(table.keys().eq(map.keys()));
        assert!(table.values().eq(map.values()));
        let parallel: Vec<_> = table.par_iter().collect();
        assert_eq!(parallel, map.iter().collect::<Vec<_>>());

        // Checkpoints written with a BTreeMap stay readable, and the other way around.
        let bytes = bincode::serialize(&table).unwrap();
        assert_eq!(bytes, bincode::serialize(&map).unwrap());
        let read: NodeTable<u64> = bincode::deserialize(&bytes).unwrap();
        assert!(read.into_iter().eq(map));
    }
}
