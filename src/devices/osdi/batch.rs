//! Persistent circuit-level groups of instances sharing a native session.

use std::{cell::RefCell, collections::BTreeMap, rc::Rc};

use super::{NativeDevice, NativeModel, NativeRuntime, runtime::Workspace};
use crate::{
    devices::{Device, ModelContext},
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

pub(in crate::devices) struct StagedSessions {
    pub(in crate::devices) replacements: Vec<(usize, Box<dyn Device>)>,
    pub(in crate::devices) retained: Vec<usize>,
}

pub(in crate::devices) fn native(device: &dyn Device) -> Option<&NativeDevice> {
    (device as &dyn std::any::Any).downcast_ref::<NativeDevice>()
}

impl Plan {
    /// Each run owns its native sessions. A context-only transition may
    /// retain that run's existing sessions if no physical setup changed.
    /// Stage new sessions independently before publishing the point.
    pub(in crate::devices) fn prepare_run<'a, 'b>(
        devices: impl Iterator<Item = (usize, &'a dyn Device)>,
        previous: impl Fn(usize) -> Option<&'b dyn Device>,
        context: &ModelContext,
    ) -> SpiceResult<StagedSessions> {
        let mut groups = BTreeMap::<usize, Vec<(usize, &NativeDevice)>>::new();
        for (ordinal, device) in devices {
            let device =
                native(device).ok_or_else(|| SpiceError::circuit("native OSDI recipe changed"))?;
            groups
                .entry(Rc::as_ptr(device.runtime()) as usize)
                .or_default()
                .push((ordinal, device));
        }
        let mut replacements: Vec<(usize, Box<dyn Device>)> = Vec::new();
        let mut retained = Vec::new();
        for lanes in groups.values() {
            if lanes.iter().all(|(ordinal, _)| {
                previous(*ordinal)
                    .and_then(native)
                    .is_some_and(|device| device.same_setup(context))
            }) {
                retained.extend(lanes.iter().map(|(ordinal, _)| *ordinal));
                continue;
            }

            let first = lanes
                .first()
                .ok_or_else(|| SpiceError::circuit("empty OSDI run group"))?
                .1;
            let mut session = first
                .runtime()
                .try_borrow()
                .map_err(|_| SpiceError::circuit("OSDI recipe runtime already borrowed"))?
                .fresh()?;
            let mut models = BTreeMap::<u32, NativeModel>::new();
            for (_, device) in lanes {
                if let std::collections::btree_map::Entry::Vacant(slot) =
                    models.entry(device.base_model_id())
                {
                    slot.insert(device.setup_run_model(&mut session, context)?);
                }
            }
            let session = Rc::new(RefCell::new(session));
            for (ordinal, device) in lanes {
                let model = models
                    .get(&device.base_model_id())
                    .ok_or_else(|| SpiceError::circuit("missing OSDI run model"))?;
                let replacement = device.setup_run_instance(&session, model, context)?;
                replacements.push((*ordinal, Box::new(replacement)));
            }
        }
        replacements.sort_unstable_by_key(|(ordinal, _)| *ordinal);
        retained.sort_unstable();
        Ok(StagedSessions {
            replacements,
            retained,
        })
    }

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
