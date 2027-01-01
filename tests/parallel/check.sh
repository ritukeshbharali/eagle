#!/bin/bash
#
# Parallel tests: runs small problems on one and on more processes, and
# compares the load-displacement data. Needs eagle-mpi-opt, built
# with PETSc:
#
#   cd tests/unittest
#   make test mpi                  builds it, runs these tests as well
#
# or, if it has been built already, start this script directly. The output
# of the runs is stored in the folder "check".
#
# The mesh is that of the tapered bar demo. It is divided in fixed ways, so
# that the border is always at the same place:
#
#   long    2 processes, cut along the bar: through the loaded right end
#   cross   2 processes, cut across the bar: the right end is on one process
#   quad    4 processes, both cuts
#
# Set MPIEXEC to use another launcher than "mpiexec --oversubscribe".

# Make sure that awk accepts a decimal point.

export LC_ALL=C

cd "$(dirname "$0")" || exit 1

mpiexec=${MPIEXEC:-mpiexec --oversubscribe}
eagle=$PWD/../../build/eagle-mpi-opt
mesh=$PWD/../../demo/research/solidmech/smallstrain/phasefield/taperBarFlexArclen/problem.mesh
tolerance=1.0e-5
failed=0

# Stop a hanging run after 300 s. macOS has no command "timeout".

if command -v timeout > /dev/null; then
  limit="timeout 300"
else
  limit="perl -e alarm(shift);exec(@ARGV) 300"
fi

if [ ! -x "$eagle" ]; then
  echo "$eagle not found; build it with: make opt PETSC=1 MPI=1"
  exit 1
fi

rm -rf check
mkdir check

# report <status> <text>: prints the result of one check.

report ()
{
  if [ "$1" = 0 ]; then
    echo "  [ OK ] $2"
  else
    echo "  [FAIL] $2"
    failed=$((failed + 1))
  fi
}

# makemap <partition>: prints the element numbers of each process.

makemap ()
{
  awk -v part="$1" '
    /^<Nodes>/     { mode = 1; next }
    /^<Elements>/  { mode = 2; next }
    /^<\//         { mode = 0 }
    { gsub(";", "") }
    mode == 1 && NF > 2 { x[$1] = $2; y[$1] = $3 }
    mode == 2 && NF > 2 {
      sx = sy = 0
      for (i = 2; i <= NF; i++) { sx += x[$i]; sy += y[$i] }
      sx /= NF - 1
      sy /= NF - 1
      right = (sx > 2.5)
      upper = (sy > 0)
      p = right + 2 * upper
      if (part == "long")  p = upper
      if (part == "cross") p = right
      list[p] = list[p] " " $1
      if (p > last) last = p
    }
    END {
      print "\n<ElementMap>"
      for (p = 0; p <= last; p++) print p list[p] ";"
      print "</ElementMap>"
    }' "$mesh"
}

# righthalf: prints the element group RightHalf: the triangles that are on
# process 1 in the partition "cross".

righthalf ()
{
  awk '
    /^<Nodes>/     { mode = 1; next }
    /^<Elements>/  { mode = 2; next }
    /^<\//         { mode = 0 }
    { gsub(";", "") }
    mode == 1 && NF > 2 { x[$1] = $2 }
    mode == 2 && NF == 4 && (x[$2] + x[$3] + x[$4]) / 3 > 2.5 {
      list = list sep $1
      sep  = ","
    }
    END {
      print "\n<ElementGroup name=\"RightHalf\">"
      print "{" list "}\n</ElementGroup>"
    }' "$mesh"
}

# run <case> <partition>: runs a case in its own folder. The
# partition "serial" means one process. A hanging run is stopped.

run ()
{
  local case=$1 part=$2 np=2
  local dir=check/$case-$part

  mkdir "$dir"
  cp "cases/$case.pro" "cases/$case.data" "$dir"
  cp "$mesh" "$dir/bar.mesh"

  if grep -q RightHalf "cases/$case.pro"; then
    righthalf >> "$dir/$case.data"
  fi

  case $part in
    serial) np=1 ;;
    quad)   np=4 ;;
  esac

  [ "$part" = serial ] || makemap "$part" > "$dir/bar.map"

  ( cd "$dir" && $limit $mpiexec -n $np "$eagle" "$case.pro" \
      < /dev/null > out.txt 2>&1 )
}

# same <dir1> <dir2>: compares the data of two runs, relative to the
# largest value in each column.

same ()
{
  [ -s "$1/lodi.dat" ] && [ -s "$2/lodi.dat" ] &&
  [ "$(wc -l < "$1/lodi.dat")" = "$(wc -l < "$2/lodi.dat")" ] &&
  paste "$1/lodi.dat" "$2/lodi.dat" | awk -v tol=$tolerance '
    function abs(a) { return a < 0 ? -a : a }
    {
      if (NF != 4) bad = 1
      for (i = 1; i <= 2; i++) {
        if (abs($i) > m[i])          m[i] = abs($i)
        if (abs($i - $(i + 2)) > d[i]) d[i] = abs($i - $(i + 2))
      }
    }
    END { exit (bad || m[1] == 0 || m[2] == 0 ||
                d[1] > tol * m[1] || d[2] > tol * m[2]) }'
}

# compare <case> <partitions ...>: checks that the parallel
# runs give the data of the serial run.

compare ()
{
  local case=$1 part
  shift

  for part in "$@"; do
    run "$case" "$part" &&
      # the mesh must have been cut as intended
      ! grep -q 'discarding' "check/$case-$part/out.txt" &&
      same "check/$case-serial" "check/$case-$part"
    report $? "$case, $part: same as on one process"
  done
}

# vtu <partition> <processes>: checks the files of the last step in the case
# paraview. Each array must have as many values as its header says, and all
# processes together must have the cells of the serial run.

vtu ()
{
  local dir=check/paraview-$1 p

  for ((p = 0; p < $2; p++)); do
    [ -s "$dir/out_p${p}_2.vtu" ] || return 1
  done

  awk -v want="$(grep -o 'NumberOfCells="[0-9]*"' \
                   check/paraview-serial/out_p0_2.vtu | tr -dc 0-9)" '
    function attr(name,  t) {
      if (! match($0, name "=\"[^\"]*\"")) return ""
      t = substr($0, RSTART, RLENGTH)
      gsub(/^[^"]*"|"$/, "", t)
      return t
    }
    /<Piece/ {
      points = attr("NumberOfPoints")
      cells  = attr("NumberOfCells")
      total += cells
      incell = 0
    }
    /<Cells>|<CellData>/ { incell = 1 }
    /<PointData/         { incell = 0 }
    /<DataArray/ {
      name = attr("Name")
      comp = attr("NumberOfComponents")
      if (name == "connectivity") comp = 3
      if (comp == "")             comp = 1
      if (comp == 0)              bad = 1
      n = 0
      arrays++
      next
    }
    /<\/DataArray>/ {
      if (n != comp * (incell ? cells : points)) bad = 1
      next
    }
    ! /</ { n += NF }
    END { exit (bad || ! arrays || ! want || total != want) }' \
      "$dir"/out_p*_2.vtu
}

# serial <case>: the reference run. Arc-length control must be reached in
# the cases with DispArclen.

serial ()
{
  run "$1" serial
  report $? "$1: runs on one process"

  if grep -q DispArclen "cases/$1.pro"; then
    grep -q EnergyArclen "check/$1-serial/$1.log"
    report $? "$1: switches to arc-length control"
  fi
}

serial  lodi
compare lodi   long cross quad

serial  surface
compare surface long cross quad

serial  arclen
compare arclen long cross quad

# The ties of the loaded nodes in arclen.data must not change the data.
# Without them, the loaded end can be divided: this must be an error.

run untied serial && same check/arclen-serial check/untied-serial
report $? "untied: same as arclen on one process"

run untied long
status=$?
[ $status != 0 ] && [ $status != 124 ] &&
  grep -q 'tie its nodes' check/untied-long/out.txt
report $? "untied, long: stops with an error"

serial  loads
compare loads  long cross quad

serial  moisture
compare moisture long cross quad

# A step that is rejected by one process must be retried by all of them.

serial  invert
grep -q 'inside out' check/invert-serial/out.txt
report $? "invert: the first step is rejected"
compare invert long cross quad

# Paraview on a group of elements that some processes do not have.

serial  paraview
vtu serial 1
report $? "paraview, serial: complete .vtu files"
compare paraview cross quad
vtu cross 2
report $? "paraview, cross: complete .vtu files"
vtu quad 4
report $? "paraview, quad: complete .vtu files"

printf '\n%d failure(s)\n' "$failed"

[ "$failed" = 0 ]
