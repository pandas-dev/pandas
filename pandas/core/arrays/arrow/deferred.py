"""
Deferred gathers of string and binary Arrow data, for ``ArrowExtensionArray``.

A ``take`` or a boolean mask that keeps at least half of such an array's memory
stores the parent array and the selection (see ``PendingTake``) and gathers on
first use. Everything here works on ``pyarrow.ChunkedArray`` and NumPy arrays
only. ``ArrowExtensionArray`` holds a ``PendingTake`` in ``_pending_take``
instead of ``_pa_array`` until the gather runs, and hooks into it at these
points:

* creating a deferred array: ``take`` and ``__getitem__`` with a mask call
  ``defer``, or ``PendingTake.select`` if the array is already deferred;
* gathering: ``__getattr__`` runs ``PendingTake.materialize`` on the first
  access to ``_pa_array``, so every other method works unchanged;
* pickling: ``__getstate__`` gathers, and never pickles the parent.

and, to avoid gathering where it is not needed:

* ``__len__`` returns the length of the selection;
* ``view`` shares the ``PendingTake``, so views gather once between them;
* ``__getitem__`` with a slice calls ``PendingTake.select_slice``, and with an
  integer ``PendingTake.value_at``;
* ``copy`` calls ``PendingTake.gather_copy``.

A frame applies a selection to each of its columns separately, but after the
first selection the deferred columns all hold the same selection array (see
``BlockManager.reindex_indexer``). Inside ``shared_selections``, the columns
compose it with the next selection's positions once between them, and keep
one array for the result, so a chain of selections costs about the same
whatever the number of deferred columns.
"""

from __future__ import annotations

from contextlib import contextmanager
from contextvars import ContextVar
import os
import threading
from typing import (
    TYPE_CHECKING,
    TypeVar,
    cast,
)

import numpy as np

from pandas.compat import HAS_PYARROW

if HAS_PYARROW:
    import pyarrow as pa

if TYPE_CHECKING:
    from collections.abc import Iterator

    from pandas._typing import npt

    _Selection = npt.NDArray[np.intp] | npt.NDArray[np.bool_]
    # the two arrays composed, held so their ids cannot be reused while the
    # entry exists, and the composed selection
    _SharedEntry = tuple[object, object, _Selection]

_ScalarT = TypeVar("_ScalarT", bound=np.generic)

# the selections composed in the innermost ``shared_selections`` block, by
# the ids of the two arrays composed; None outside one
_shared: ContextVar[dict[tuple[int, int], _SharedEntry] | None] = ContextVar(
    "_shared_selections", default=None
)

# A selection is deferred only if its values take at least this share of the
# memory that deferring would keep alive, and is gathered right away otherwise.
# Few bytes are copied then, while deferring would keep all of the parent for
# them: filtering each chunk of a large file to a few rows would hold the whole
# file. This way a deferred take keeps at most 1 / _MIN_DEFERRED_SHARE times
# the memory of its values alive.
_MIN_DEFERRED_SHARE = 0.5

# The number of selected values whose lengths are read to estimate the size of
# a selection. Reading every length would take a good part of a gather's time.
_SIZE_SAMPLE = 1024

# The number of forks between the first process and this one. A lock that
# another thread held during a fork is never released in the child, so a
# PendingTake replaces a lock made before the last fork (see _acquire).
_forks = 0
_replace_lock = threading.RLock()


def _after_fork_in_child() -> None:
    global _forks, _replace_lock
    _forks += 1
    _replace_lock = threading.RLock()


if hasattr(os, "register_at_fork"):
    os.register_at_fork(after_in_child=_after_fork_in_child)


@contextmanager
def shared_selections() -> Iterator[None]:
    """
    Within this block, deferred takes that compose the same selection array
    with the same positions array share the result, if the positions can
    never change (see ``freeze``).

    For a frame operation that selects the same rows from each column. The
    composed selections are kept only until the block exits, along with the
    arrays they were composed from, so an id cannot be reused meanwhile.
    """
    token = _shared.set({})
    try:
        yield
    finally:
        _shared.reset(token)


def _take_by_chunk(
    parent: pa.ChunkedArray, indices: npt.NDArray[np.intp]
) -> pa.ChunkedArray:
    """
    ``parent.take(indices)`` for sorted ``indices``, one chunk at a time.

    The result keeps the chunk boundaries of ``parent``, as ``filter`` does.
    """
    lengths = np.fromiter((len(chunk) for chunk in parent.chunks), dtype=np.intp)
    ends = np.cumsum(lengths)
    pieces = np.split(indices, np.searchsorted(indices, ends[:-1]))
    chunks = [
        chunk.take(pa.array(piece - (end - length)))
        for chunk, piece, end, length in zip(
            parent.chunks, pieces, ends, lengths, strict=True
        )
        if len(piece)
    ]
    return pa.chunked_array(chunks, type=parent.type)


def _filter(parent: pa.ChunkedArray, mask: npt.NDArray[np.bool_]) -> pa.ChunkedArray:
    """``parent.filter(mask)``, applied chunk by chunk."""
    # pa.array(mask) converts one value at a time; packing the bits with
    # NumPy is over 10x faster
    bits = pa.py_buffer(np.packbits(mask, bitorder="little"))
    return parent.filter(pa.Array.from_buffers(pa.bool_(), len(mask), [None, bits]))


def _combine_chunks(values: pa.ChunkedArray) -> pa.ChunkedArray:
    """
    ``values`` in one chunk, as ``take`` returns them, if they fit in one.
    """
    if values.num_chunks <= 1:
        return values
    try:
        return pa.chunked_array([pa.concat_arrays(values.chunks)])
    except pa.ArrowInvalid:
        # over 2 GiB of values with 32-bit offsets
        return values


def _gather(parent: pa.ChunkedArray, indices: npt.NDArray[np.intp]) -> pa.ChunkedArray:
    """
    ``parent.take(indices)``, without concatenating ``parent`` where possible.

    ``ChunkedArray.take`` concatenates the chunks first. That copies all of
    ``parent``, however few values are taken, and overflows the 32-bit
    offsets of ``string`` and ``binary`` once ``parent`` holds more than
    2 GiB. Positions that only increase, which every boolean mask of a
    frame produces, select what a mask does, so they are gathered with
    ``filter``, which works chunk by chunk. Other positions are taken as
    they are, and only if that overflows, gathered chunk by chunk, which
    loops over the chunks in Python. The overflow is found before any
    values are copied, so trying costs little.
    """
    if parent.num_chunks <= 1:
        return parent.take(pa.array(indices))
    if bool((indices[1:] > indices[:-1]).all()):
        mask = np.zeros(len(parent), dtype=bool)
        mask[indices] = True
        return _combine_chunks(_filter(parent, mask))
    try:
        return parent.take(pa.array(indices))
    except pa.ArrowInvalid:
        if pa.types.is_large_string(parent.type) or pa.types.is_large_binary(
            parent.type
        ):
            raise
    if bool((indices[1:] >= indices[:-1]).all()):
        return _take_by_chunk(parent, indices)
    # gather in sorted order, then restore the requested order; this only
    # fails if the result itself is over 2 GiB
    order = np.argsort(indices, kind="stable")
    inverse = np.empty_like(order)
    inverse[order] = np.arange(len(order))
    return _take_by_chunk(parent, indices[order]).take(pa.array(inverse))


def _select(
    parent: pa.ChunkedArray,
    selection: npt.NDArray[np.intp] | npt.NDArray[np.bool_],
) -> pa.ChunkedArray:
    """
    The rows of ``parent`` at ``selection``: positions, or a boolean mask.

    A mask is applied with ``filter`` and positions with ``take``, as an
    eager selection would: ``filter`` copies runs of selected values at
    once, which is much faster than ``take`` for a mask that keeps most rows.
    """
    if selection.dtype == np.bool_:
        return _filter(parent, cast("npt.NDArray[np.bool_]", selection))
    # a step slice of a deferred take leaves a strided view, which pa.array
    # must copy, and copies more slowly than NumPy (for 1.7M positions,
    # 2.9 ms against 1.7 ms); a contiguous array is used without a copy
    return _gather(parent, np.ascontiguousarray(selection, dtype=np.intp))


def _sample_positions(
    selection: npt.NDArray[np.intp] | npt.NDArray[np.bool_],
) -> npt.NDArray[np.intp]:
    """Positions of some of the selected rows, or all of them if few."""
    n = len(selection)
    if n <= _SIZE_SAMPLE:
        where = np.arange(n)
    else:
        # one random row from each of evenly sized stretches: evenly spaced
        # rows could follow a pattern in the data
        jitter = np.random.default_rng(0).random(_SIZE_SAMPLE)
        where = ((np.arange(_SIZE_SAMPLE) + jitter) * (n / _SIZE_SAMPLE)).astype(
            np.intp
        )
    if selection.dtype == np.bool_:
        return where[selection[where]]
    return selection[where].astype(np.intp, copy=False)


def _value_lengths(
    parent: pa.ChunkedArray, positions: npt.NDArray[np.intp]
) -> npt.NDArray[np.int64]:
    """The length in bytes of the values at ``positions``, a null as any other."""
    chunks = parent.chunks
    ends = np.cumsum([len(chunk) for chunk in chunks])
    chunk_ids = np.searchsorted(ends, positions, side="right")
    result = np.empty(len(positions), dtype=np.int64)
    for i in np.unique(chunk_ids):
        chunk = chunks[i]
        here = chunk_ids == i
        dtype = np.dtype(np.int32 if _offset_width(chunk.type) == 4 else np.int64)
        offsets = np.frombuffer(chunk.buffers()[1], dtype=dtype)
        at = positions[here] - (ends[i] - len(chunk)) + chunk.offset
        result[here] = offsets[at + 1] - offsets[at]
    return result


def _offset_width(pa_type: pa.DataType) -> int:
    is_large = pa.types.is_large_string(pa_type) or pa.types.is_large_binary(pa_type)
    return 8 if is_large else 4


def _worth_deferring(
    parent: pa.ChunkedArray,
    selection: npt.NDArray[np.intp] | npt.NDArray[np.bool_],
    length: int,
) -> bool:
    """
    Whether the ``length`` selected values take a large enough share of the
    memory they would keep alive (see ``_MIN_DEFERRED_SHARE``).

    That is all of the buffers of ``parent``, which may be a short slice of
    them. The size of the values is estimated from a sample.
    """
    needed = parent.get_total_buffer_size() * _MIN_DEFERRED_SHARE
    positions = _sample_positions(selection)
    if not len(positions):
        return not needed
    mean = _value_lengths(parent, positions).mean()
    return bool(length * (mean + _offset_width(parent.type)) >= needed)


def _drop_unused_validity(values: pa.ChunkedArray) -> pa.ChunkedArray:
    """
    ``values`` of a string or binary type, without the validity bitmap of
    any chunk that has no nulls.

    ``take`` and ``filter`` allocate a bitmap even when nothing is null,
    which a copy of an eager array drops, since ``pa.concat_arrays`` does.
    Dropping it, which copies nothing, gives a copy of a deferred take the
    same buffers, and so the same ``nbytes``.
    """
    chunks = [
        pa.Array.from_buffers(
            chunk.type,
            len(chunk),
            [None, *chunk.buffers()[1:]],
            null_count=0,
            offset=chunk.offset,
        )
        if chunk.null_count == 0 and chunk.buffers()[0] is not None
        else chunk
        for chunk in values.chunks
    ]
    return pa.chunked_array(chunks, type=values.type)


class PendingTake:
    """
    A ``take`` or boolean mask on string or binary data that has not run yet.

    Gathering string and binary values copies every byte of every selected
    value, which dominates merges and boolean-mask filtering of wide frames,
    while many of the gathered columns are never used afterwards. An
    ``ArrowExtensionArray`` built by ``take`` or a boolean mask therefore
    stores the parent array and the selection (the positions, or the mask)
    instead of ``_pa_array``, and gathers on first access to ``_pa_array``
    (see ``ArrowExtensionArray.__getattr__``). Further takes, slices and
    masks compose with the selection, so a chain of them runs as a single
    gather. Views share one instance, so the gather runs once for all of them
    and they share its buffers.

    A contiguous slice of a deferred take holds only the take it was cut from
    (``origin``) and where it starts. Once that take is gathered, the slice is
    a view of its result, as a slice of an eager result is, and does not keep
    the parent alive. Before, it gathers only its own rows, so displaying a
    large result stays cheap. A slice of such a slice links to the same take,
    so the links are never more than one deep.

    Slices, copies and small selections of a deferred take each gather on
    their own, which would cost more than an eager take if repeated. The rows
    they read are counted (see ``_gathers_whole``), and once they would exceed
    the length of the take, it is gathered whole and serves them all. If the
    parent has several chunks, a gather may read all of it however few rows it
    returns, so it counts as that many: only the first runs on its own.

    Like a slice, which is a view of its parent's buffers, a deferred take
    keeps its parent alive until it is gathered, so a selection of
    little of what the parent holds is never deferred. ``copy`` returns an array
    gathered into new buffers, which does not keep the parent alive, but
    leaves the array it was called on deferred.
    """

    __slots__ = (
        "forks",
        "length",
        "lock",
        "origin",
        "origin_start",
        "parent",
        "positions",
        "result",
        "rows_read",
        "selection",
    )

    def __init__(
        self,
        parent: pa.ChunkedArray | None,
        selection: npt.NDArray[np.intp] | npt.NDArray[np.bool_] | None,
        length: int,
    ) -> None:
        # both None for a contiguous slice, which reads them from its origin
        self.parent: pa.ChunkedArray | None = parent
        self.selection: npt.NDArray[np.intp] | npt.NDArray[np.bool_] | None = selection
        # the positions of a mask's selected rows, computed when needed
        self.positions: npt.NDArray[np.intp] | None = None
        self.length = length
        self.result: pa.ChunkedArray | None = None
        # reentrant, since a signal handler or a finalizer that runs during a
        # gather may read the same take
        self.lock = threading.RLock()
        self.forks = _forks
        # the deferred take this is a contiguous slice of, from origin_start
        self.origin: PendingTake | None = None
        self.origin_start = 0
        # rows read so far by gathers of parts and copies of this take
        self.rows_read = 0

    @classmethod
    def slice_of(cls, origin: PendingTake, start: int, length: int) -> PendingTake:
        """``length`` rows of ``origin`` from ``start``."""
        result = cls(None, None, length)
        result.origin = origin
        result.origin_start = start
        return result

    def __len__(self) -> int:
        return self.length

    def _acquire(self) -> threading.RLock:
        """
        The lock, for use in a ``with`` statement, replaced first if it was
        made before this process was forked. The state it guards is valid at
        any point of a gather, so the child can gather again.
        """
        if self.forks != _forks:
            with _replace_lock:
                if self.forks != _forks:
                    self.lock = threading.RLock()
                    self.forks = _forks
        return self.lock

    def slice_origin(self) -> tuple[PendingTake, int]:
        """
        The take a contiguous slice of this one is cut from, and where this
        one starts in it: its own origin if it is a slice of a take that has
        not been gathered, else itself.
        """
        with self._acquire():
            if self.origin is not None:
                return self.origin, self.origin_start
            return self, 0

    def _gathers_whole(self, length: int) -> bool:
        """
        Whether a gather of ``length`` rows of this take, or of a copy of it,
        should read them from its result, gathering that first if needed,
        rather than from the parent. The rows it reads are counted if not.
        """
        with self._acquire():
            if self.result is not None:
                return True
            assert self.parent is not None
            cost = length if self.parent.num_chunks <= 1 else len(self.parent)
            if self.rows_read and self.rows_read + cost > self.length:
                return True
            self.rows_read += cost
            return False

    def source(
        self, *, positions: bool = False
    ) -> tuple[pa.ChunkedArray, npt.NDArray[np.intp] | npt.NDArray[np.bool_] | None]:
        """
        The parent and the selection if the gather has not run, else the
        result and None. With ``positions``, a mask is returned as the
        positions it selects.
        """
        with self._acquire():
            if self.result is None and self.origin is not None:
                start = self.origin_start
                parent, base = self.origin.source(positions=True)
                if base is not None:
                    return parent, base[start : start + self.length]
                # the origin has been gathered: this is a view of its result
                self._set_result(parent.slice(start, self.length))
            if self.result is not None:
                return self.result, None
            assert self.parent is not None
            assert self.selection is not None
            if positions and self.selection.dtype == np.bool_:
                if self.positions is None:
                    self.positions = np.flatnonzero(self.selection)
                return self.parent, self.positions
            return self.parent, self.selection

    def _set_result(self, result: pa.ChunkedArray) -> None:
        """Store the gathered values, and release what they came from."""
        # a signal handler that read this take during its gather may have
        # stored a result, which others may already share
        if self.result is None:
            self.result = result
        self.parent = self.selection = self.positions = None
        self.origin = None

    def materialize(self) -> pa.ChunkedArray:
        with self._acquire():
            # a slice only ever locks the take it was cut from, never the
            # other way round, so the locks cannot deadlock
            origin = self.origin
            if origin is not None and origin._gathers_whole(self.length):
                origin.materialize()
            values, base = self.source()
            if base is not None:
                self._set_result(_select(values, base))
            assert self.result is not None
            return self.result

    def _gather_whole_if_due(self, length: int) -> bool:
        """
        Gather the take this is a slice of, or this one, if a gather of
        ``length`` of its rows should (see ``_gathers_whole``), and return
        whether it did.
        """
        origin, _ = self.slice_origin()
        if not origin._gathers_whole(length):
            return False
        origin.materialize()
        return True

    def select(
        self, positions: npt.NDArray[np.integer] | npt.NDArray[np.bool_] | slice
    ) -> PendingTake | pa.ChunkedArray | None:
        """
        The rows of this take at ``positions``, composed with its selection
        so they are gathered straight from the parent: a ``PendingTake``, or
        the gathered values if they are few (see ``_worth_deferring``).
        None if this take has already been gathered, so the caller should
        select from its result; this includes a take gathered here because
        too many small selections were made from it.

        A mask is kept as a mask, to be gathered with ``filter``, while only
        masks are applied to it; a take or a slice of it composes with the
        positions it selects.
        """
        is_mask = isinstance(positions, np.ndarray) and positions.dtype == np.bool_
        parent, base = self.source(positions=not is_mask)
        if base is None:
            return None
        shared = None
        if isinstance(positions, np.ndarray) and is_immutable(positions):
            # positions that can never change: equal arrays compose equally
            shared = _shared.get()
        key = (id(base), id(positions))
        if shared is not None:
            entry = shared.get(key)
            if entry is not None:
                # another column composed this pair already: share its result
                return self._defer_or_gather(parent, entry[2])
        composed: npt.NDArray[np.intp] | npt.NDArray[np.bool_]
        if base.dtype == np.bool_:
            # a mask of a mask: select among the rows ``base`` keeps
            assert isinstance(positions, np.ndarray)
            composed = base.copy()
            composed[base] = positions
        else:
            # indexing a NumPy array with an array or a slice: a new array
            # or a view of ``base``, which is never modified
            composed = base[positions]
        if shared is not None:
            # columns share it from now on. Nothing writes to a selection,
            # and only the deferred takes hold this new array, so the flag
            # keeps it unchanged without copying it into ``bytes``.
            composed.flags.writeable = False
            shared[key] = (base, positions, composed)
        return self._defer_or_gather(parent, composed)

    def _defer_or_gather(
        self,
        parent: pa.ChunkedArray,
        composed: npt.NDArray[np.intp] | npt.NDArray[np.bool_],
    ) -> PendingTake | pa.ChunkedArray | None:
        """
        The rows of ``parent`` at ``composed``, some of this take's rows, for
        ``select``.
        """
        length = _selection_length(composed)
        if not length:
            return _no_values(parent)
        if _worth_deferring(parent, composed, length):
            return PendingTake(parent, composed, length)
        if self._gather_whole_if_due(length):
            return None
        return _select(parent, composed)

    def select_slice(self, item: slice) -> PendingTake | pa.ChunkedArray | None:
        """
        ``select(item)`` for a slice: this take itself for a full slice,
        which is a view; a contiguous slice keeps a link to the take it is
        cut from, so overlapping slices share one gather.
        """
        start, stop, step = item.indices(self.length)
        if (start, stop, step) == (0, self.length, 1):
            return self
        if self.source()[1] is None:
            return None
        if step != 1:
            return self.select(item)
        length = max(stop - start, 0)
        if not length:
            return _no_values(self.source()[0])
        origin, offset = self.slice_origin()
        return PendingTake.slice_of(origin, offset + start, length)

    def value_at(self, i: int | np.integer) -> pa.Scalar | None:
        """
        The value at position ``i``, read from the parent without gathering;
        None if this take has been gathered or ``i`` is out of bounds.
        """
        parent, base = self.source(positions=True)
        if base is None or not -len(base) <= i < len(base):
            return None
        return parent[int(base[i])]

    def gather_copy(self) -> pa.ChunkedArray | None:
        """
        The values gathered into new buffers, which do not keep the parent
        alive, leaving this take deferred; None if it has been gathered,
        which repeated copies do.
        """
        if self._gather_whole_if_due(self.length):
            return None
        parent, base = self.source()
        if base is None:
            return None
        return _drop_unused_validity(_select(parent, base))


def freeze(values: npt.NDArray[_ScalarT]) -> npt.NDArray[_ScalarT]:
    """
    A copy of ``values`` in memory that can never change, so that deferred
    takes can keep it as it is (see ``is_immutable``).
    """
    return np.frombuffer(values.tobytes(), dtype=values.dtype)


def is_immutable(values: np.ndarray) -> bool:
    """
    Whether the memory of ``values`` can never change: it belongs to a
    ``bytes`` object, as that of an array made by ``freeze`` does. A
    read-only flag is not enough, since the owner of the memory can make it
    writeable again.
    """
    base: object = values
    while isinstance(base, np.ndarray):
        base = base.base
    return isinstance(base, bytes)


def _selection_length(
    selection: npt.NDArray[np.intp] | npt.NDArray[np.bool_],
) -> int:
    if selection.dtype == np.bool_:
        return int(np.count_nonzero(selection))
    return len(selection)


def defer(
    parent: pa.ChunkedArray,
    positions: npt.NDArray[np.integer] | npt.NDArray[np.bool_],
    *,
    copy: bool = True,
) -> PendingTake | pa.ChunkedArray:
    """
    The rows of ``parent`` at ``positions``, as a ``PendingTake``, or the
    gathered values if they are few (see ``_worth_deferring``).

    Integer ``positions`` must be in bounds and non-negative, and a boolean
    mask must have the length of ``parent``. Unless ``copy`` is False,
    either is copied before being stored, since the caller may modify its
    indexer afterwards.
    """
    # without ``copy``, copy only to convert the dtype
    copy_if = True if copy else None
    composed: npt.NDArray[np.intp] | npt.NDArray[np.bool_]
    if positions.dtype == np.bool_:
        composed = np.array(positions, dtype=np.bool_, copy=copy_if)
    else:
        composed = np.array(positions, dtype=np.intp, copy=copy_if)
    length = _selection_length(composed)
    if not length:
        return _no_values(parent)
    if _worth_deferring(parent, composed, length):
        return PendingTake(parent, composed, length)
    return _select(parent, composed)


def _no_values(parent: pa.ChunkedArray) -> pa.ChunkedArray:
    """An empty array of the type of ``parent``, which it does not keep alive."""
    return pa.chunked_array([pa.array([], type=parent.type)])
