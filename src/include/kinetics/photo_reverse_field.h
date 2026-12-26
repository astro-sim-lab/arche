// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// photo_reverse_field.h — run-time names of PhotoReverseField (core/state.h),
// the radiation field in the detailed-balance reverse of the reactions that
// emit a photon.  The coefficients themselves are computed in
// compute_reverse_loop (kinetics/rates.h, Tgas) and apply_photo_reverse_mix
// (models/rate_kernel.h, Mix).
// ---------------------------------------------------------------------------
#include <initializer_list>
#include <string>
#include <string_view>

#include "core/state.h"  // PhotoReverseField, abundance::to_lower_ascii

namespace arche {

// True for the two enumerators; false for a value made by a cast.
inline constexpr bool photo_reverse_field_valid(PhotoReverseField f) {
  switch (f) {
    case PhotoReverseField::Tgas:
    case PhotoReverseField::Mix:
      return true;
  }
  return false;
}

// Run-time name: tgas, mix.
inline constexpr const char* photo_reverse_field_name(PhotoReverseField f) {
  switch (f) {
    case PhotoReverseField::Tgas:
      return "tgas";
    case PhotoReverseField::Mix:
      return "mix";
  }
  return "invalid";
}

// One-line description (written to the HDF5 output).
inline constexpr const char* photo_reverse_field_description(
    PhotoReverseField f) {
  switch (f) {
    case PhotoReverseField::Tgas:
      return "k_rev = (1 - exp(-tau)) k_f(T_gas) K(T_gas): a radiation field "
             "(1 - exp(-tau)) B(T_gas), as in Nakauchi, Omukai & Susa 2021, "
             "MNRAS 502, 3394, eq. 9";
    case PhotoReverseField::Mix:
      return "k_rev = (1 - exp(-tau)) [w_gas k_f(T_gas) K(T_gas) + w_gr "
             "R_gr], w_gr = kappa_gr / (kappa_gas + kappa_gr), R_gr = "
             "k_f(T_gr) K(T_gr) capped by k_f(T_gas) K(T_gas) when T_gr < "
             "T_gas: a radiation field made by the gas and the grains";
  }
  return "invalid";
}

// Parse a run-time name (case-insensitive).  Returns false, leaving `out`
// unchanged, for anything else (the caller stops the run).
inline bool parse_photo_reverse_field(std::string_view s,
                                      PhotoReverseField& out) {
  const std::string v = abundance::to_lower_ascii(s);
  for (const PhotoReverseField f :
       {PhotoReverseField::Tgas, PhotoReverseField::Mix}) {
    if (v == photo_reverse_field_name(f)) {
      out = f;
      return true;
    }
  }
  return false;
}

}  // namespace arche
