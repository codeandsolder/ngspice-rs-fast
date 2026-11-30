//! Persistent circuit-level groups of instances sharing a native session.

use std::{cell::RefCell, collections::BTreeMap, rc::Rc};

use super::{NativeDevice, NativeRuntime, runtime::Workspace};
use crate::{
    devices::Device,
    primitives::{SpiceError, SpiceResult},
};

struct Lane {
    ordinal: usize,
    workspace: Rc<RefCell<Workspace>>,
}

struct Group {
    runtime: Rc<RefCell<NativeRuntime>>,
    lanes: Vec<Lane>,
}

#[derive(Default)]
pub(in crate::devices) struct Plan {
    groups: Vec<Group>,
}

pub(in crate::devices) fn native(device: &dyn Device) -> Option<&NativeDevice> {
    (device as &dyn std::any::Any).downcast_ref::<NativeDevice>()
}

impl Plan {
    pub(in crate::devices) fn new<'a>(
        devices: impl Iterator<Item = (usize, &'a dyn Device)>,
    ) -> Self {
        let mut groups = Vec::<Group>::new();
        let mut slots = BTreeMap::new();
        for (ordinal, device) in devices {
            let Some(device) = native(device) else {
                continue;
            };
            let runtime = device.runtime();
            let key = Rc::as_ptr(runtime) as usize;
            let index = *slots.entry(key).or_insert_with(|| {
                let index = groups.len();
                groups.push(Group {
                    runtime: Rc::clone(runtime),
                    lanes: Vec::new(),
                });
                index
            });
            groups[index].lanes.push(Lane {
                ordinal,
                workspace: Rc::clone(device.workspace()),
            });
        }
        Self { groups }
    }

    pub(in crate::devices) fn evaluate(
        &self,
        mut prepare: impl FnMut(usize) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        for group in &self.groups {
            for lane in &group.lanes {
                prepare(lane.ordinal)?;
            }
            group
                .runtime
                .try_borrow_mut()
                .map_err(|_| SpiceError::circuit("OSDI runtime already borrowed"))?
                .evaluate_workspaces(group.lanes.iter().map(|lane| lane.workspace.as_ref()))?;
        }
        Ok(())
    }
}
