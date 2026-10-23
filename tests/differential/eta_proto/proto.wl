(* Runs the differential cases through the prototype QSCWeakCoupling2.m (read-only).
   Set protoPath to the package and dir to this directory before evaluating. *)
Module[{cases, out},
  Get[protoPath];
  LoadΣtools;
  cases = Import[dir <> "cases.json", "RawJSON"];
  out = Table[
    Module[{e = ToExpression[c["proto"]], r},
      r = TimeConstrained[
        If[c["op"] === "sigma", Expand[Σf[e]], Expand[Expand[e] //. etacomb]],
        30, $Failed];
      ToString[r, InputForm, CharacterEncoding -> "ASCII"]],
    {c, cases}];
  Export[dir <> "proto_out.json", out, "RawJSON"];
  Length[out]]
