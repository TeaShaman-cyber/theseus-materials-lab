"""Diagnostic-only source markers, applied to each exact QE variant."""
import re
import sys
from pathlib import Path


def once(text, needle, replacement):
    if text.count(needle) != 1:
        raise ValueError(f"expected exactly one source anchor: {needle!r}")
    return text.replace(needle, replacement, 1)


def mark(label, fields=""):
    fmt = "(A,2(1X,I0))" if not fields else "(A,2(1X,I0),3(1X,I0))"
    args = ", " + fields if fields else ""
    return (
        "  if (ionode) then\n"
        "    call system_clock(trace_ticks,trace_rate)\n"
        f"    write(stdout,'{fmt}') 'QE_TRACE {label}', trace_ticks,trace_rate{args}\n"
        "    flush(stdout)\n"
        "  endif\n"
    )


def add_after(text, anchor, label, fields=""):
    return once(text, anchor, anchor + "\n" + mark(label, fields).rstrip("\n"))


def add_before(text, anchor, label, fields=""):
    return once(text, anchor, mark(label, fields) + anchor)


def instrument(text, name):
    if "QE_TRACE " in text:
        raise ValueError("already instrumented")
    # Keep tracing on QE's I/O rank; no collectives or physics changes.
    if name == "dvanqq":
        text = once(text, "  USE kinds, only : DP", "  USE kinds, only : DP\n  USE io_global, ONLY : stdout, ionode")
    elif name == "phq_init":
        text = once(text, "ONLY : stdout", "ONLY : stdout, ionode")
    elif name == "solve_e":
        text = once(text, "ONLY : ionode", "ONLY : ionode, stdout")
    elif name in ("drho", "addusddens_pulay"):
        text = once(text, "  implicit none", "  USE io_global, ONLY : stdout, ionode\n  implicit none")
    else:
        raise ValueError(name)
    found = re.findall(r"(?im)^\s*implicit none\s*$", text)
    if len(found) != 1:
        raise ValueError("unexpected implicit none")
    anchor = found[0]
    text = once(text, anchor, "\n  USE iso_fortran_env, ONLY : int64\n" + anchor
                + "\n  integer(int64) :: trace_ticks,trace_rate\n")
    if name == "dvanqq":
        text = add_before(text, "  if (.not.okvan) return", "dvanqq.entry")
        text = add_after(text, "  call start_clock ('dvanqq')", "dvanqq.active")
        if "do pair0 = 1, npairs, projector_group" in text:
            text = add_after(text, "           active = min(projector_group,npairs-pair0+1)",
                             "dvanqq.group", "ntb,pair0,active")
        else:
            text = add_after(text, "              ijh = ijtoh(ih,jh,ntb) ",
                             "dvanqq.pair", "ntb,ih,jh")
        text = add_before(text, "  call mp_sum(  int1, intra_bgrp_comm )", "dvanqq.reduce.begin")
        text = add_after(text, "  call mp_sum(  int5, intra_bgrp_comm )", "dvanqq.reduce.end")
        text = add_before(text, "  call stop_clock ('dvanqq')", "dvanqq.exit")
    elif name == "phq_init":
        for call, label in [
            ("CALL start_clock( 'phq_init' )", "phq_init.active"),
            ("CALL dvanqq()", "dvanqq.call.end"),
            ("CALL drho()", "drho.end"),
            ("CALL compute_qdipol(dpqq)", "compute_qdipol.end"),
            ("CALL qdipol_cryst()", "qdipol_cryst.end"),
        ]:
            text = add_after(text, call, label)
        for call, label in [
            ("  CALL dvanqq()", "dvanqq.call.begin"),
            ("  CALL drho()", "drho.begin"),
            ("     CALL compute_qdipol(dpqq)", "compute_qdipol.begin"),
            ("     CALL qdipol_cryst()", "qdipol_cryst.begin"),
            ("  CALL stop_clock( 'phq_init' )", "phq_init.exit"),
        ]:
            text = add_before(text, call, label)
    elif name == "drho":
        for anchor, label in [
            ("  call stop_clock('drhous')", "drho.density.end"),
            ("  allocate (dvlocin(dffts%nnr))", "drho.local.begin"),
            ("  call mp_sum ( dyn00, inter_pool_comm )", "drho.local.end"),
            ("  call stop_clock ('drho')", "drho.exit"),
        ]:
            text = add_before(text, anchor, label)
        text = add_before(text, "  IF (noncolin) THEN\n     allocate (dbecsum_nc(", "drho.density.begin")
        text = add_before(text, "     call addusddens_pulay (drhoust,", "drho.pulay.begin", "irr_batch,npe_total,mode_batch_start")
        # Anchor after the complete call, not inside its arguments.
        text = add_after(text, "mode_batch_start, npe_total)", "drho.pulay.end", "irr_batch,npe_total,mode_batch_start")
    elif name == "addusddens_pulay":
        text = add_after(text, "  CALL start_clock ('addusddens_pulay')", "pulay.active")
        text = add_after(text, "  aux(:,:,:) = (0.d0, 0.d0)", "pulay.contraction.begin")
        text = add_before(text, "  !     convert aux to real space", "pulay.contraction.end")
        text = add_before(text, "  call stop_clock ('addusddens_pulay')", "pulay.exit")
    else:
        text = add_after(text, "  call start_clock ('solve_e')", "solve_e.active")
        text = add_before(text, "        CALL dvpsi_e(ik, ipol)", "solve_e.dvpsi.begin", "ik,ipol,ikk")
        text = add_after(text, "        CALL dvpsi_e(ik, ipol)", "solve_e.dvpsi.end", "ik,ipol,ikk")
        text = add_before(text, "  CALL dfpt_kernel('PHONON',", "solve_e.kernel.begin")
        text = add_after(text, "                   write_rec_callback = write_rec, stop_callback = stop_smoothly_ph)",
                         "solve_e.kernel.end")
        text = add_before(text, "  call stop_clock ('solve_e')", "solve_e.exit")
    return text


if __name__ == "__main__":
    root = Path(sys.argv[1]) / "PHonon/PH"
    for name in ("dvanqq", "phq_init", "solve_e", "drho", "addusddens_pulay"):
        p = root / (name + ".f90")
        p.write_text(instrument(p.read_text(), name))
