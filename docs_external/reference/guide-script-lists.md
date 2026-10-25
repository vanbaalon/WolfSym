# Scripts: lists and structure

The list and structure library of `.ws` scripts: the Mathematica-style functions for building, selecting,
transforming and counting lists, and for taking expressions apart. A list is written `{1, 2, 3}`; parts are
1-based (as in Mathematica) and negative indices count from the end. A function argument is a name
(`evenQ`, `f`), a pure function `x |-> x^2` or `(a, b) |-> a + b`, or a user function `f(x) := ...`.

Conventions shared by the whole library.
- Equality is structural: `deleteDuplicates`, `union`, `complement` and `intersection` compare elements with
  `same` equality (`1/2` equals `2/4`; `1` and `x` differ). `cases`, `deleteCases`, `matchQ`, `count`,
  `position`, `memberQ` and `freeQ` accept patterns; a pattern without blanks is a literal compared by
  equality.
- A sum or product is read as a list of its terms or factors in Mathematica's canonical order by `first`,
  `last`, `rest`, `most`, `reverse`, `map`, `join`, `part` and `length`. The result of `rest(a + b + c)` is the
  list `{b, c}`, not `b + c` as in Mathematica; only `map` rebuilds the head (`map(f, a + b)` is `f(a) + f(b)`).
- A pure function body extends over comparisons and logic: `x |-> x > 2` is a predicate and
  `map(t |-> t^2, l)` works. Only `//`, `|>` and `@` end the body; parenthesise a pure function that is
  followed by one of those.
- Inexact numbers are not accepted (`2.5` is an error): write fractions.

## Building lists

- [`range`](range.md) — the list {1, 2, ..., n}.
- [`rangeList`](rangeList.md) — the list {1, ..., n}; same as `range(n)`.
- [`array`](array.md) — the list {f(1), ..., f(n)}.
- [`constantArray`](constantArray.md) — the list of n copies of c.
- [`identity`](identity.md) — the n x n identity matrix as a list of rows.
- [`padLeft`](padLeft.md) — list padded with 0 on the left (or cut, keeping the last n elements) to length n.
- [`padRight`](padRight.md) — list padded with 0 on the right (or cut, keeping the first n elements) to length n.
- [`join`](join.md) — the concatenation of the lists (any number, including none empty).
- [`append`](append.md) — list with x added as a last element.
- [`prepend`](prepend.md) — list with x added as a first element.
- [`riffle`](riffle.md) — list with x inserted between consecutive elements.
- [`arrayFlatten`](arrayFlatten.md) — the matrix assembled from a list of rows of matrix blocks.
- [`tuples`](tuples.md) — all lists of n elements chosen from list with repetition, in lexicographic order.

## Selecting and testing

- [`select`](select.md) — the elements e of list with crit(e) true, in order.
- [`cases`](cases.md) — the elements of list that match pattern.
- [`deleteCases`](deleteCases.md) — the elements of list that do not match pattern.
- [`delete`](delete.md) — list without its k-th element (negative k counts from the end).
- [`count`](count.md) — the number of elements of list equal to x.
- [`position`](position.md) — the list of the positions {k1, k2, ...} of the parts of expr that match p (a value or a pattern), at every level.
- [`memberQ`](memberQ.md) — true when x equals one of the elements of list.
- [`freeQ`](freeQ.md) — true when no part of expr, at any level, matches p (a symbol, a value or a pattern).
- [`matchQ`](matchQ.md) — true when expr matches pattern.
- [`headQ`](headQ.md) — true when the head of expr is the named head (a string).

## Transforming

- [`map`](map.md) — the list {f(e1), f(e2), ...}.
- [`mapApply`](mapApply.md) — f applied to the elements of each sublist: {f(x1, x2, ...), ...}.
- [`mapAt`](mapAt.md) — list with f applied to its k-th element (negative k counts from the end).
- [`mapThread`](mapThread.md) — the list {f(l1[1], l2[1], ...), f(l1[2], l2[2], ...), ...}.
- [`thread`](thread.md) — f threaded over its list arguments: {f(l1[1], l2[1], ...), ...}; non-list arguments repeat.
- [`apply`](apply.md) — the operator A (built with `op`, a sum, product or power of operators) applied to the function f.
- [`applyList`](applyList.md) — f called with the elements of list as its arguments: f(e1, e2, ...).
- [`outer`](outer.md) — the matrix {{f(a, b) for b in l2} for a in l1}.
- [`fold`](fold.md) — f applied successively: f(f(f(x, e1), e2), e3), ...
- [`nest`](nest.md) — f applied n times to x.
- [`nestList`](nestList.md) — the list {x, f(x), f(f(x)), ..., f^n(x)} of n + 1 iterates.
- [`accumulate`](accumulate.md) — the running sums {e1, e1 + e2, e1 + e2 + e3, ...}.
- [`differences`](differences.md) — the successive differences {e2 - e1, e3 - e2, ...}.
- [`total`](total.md) — the sum of the elements of list (0 for the empty list).
- [`timesList`](timesList.md) — the product of the elements of list (1 for the empty list).
- [`flatten`](flatten.md) — list with all nested lists spliced into one flat list.
- [`partition`](partition.md) — the consecutive non-overlapping sublists of length n (an incomplete tail is dropped).
- [`reverse`](reverse.md) — list in reverse order.
- [`sort`](sort.md) — list in canonical order: numbers by value, then everything else by printed form.
- [`deleteDuplicates`](deleteDuplicates.md) — list with repeated elements removed, keeping the first occurrence of each.
- [`union`](union.md) — the sorted list of the distinct elements occurring in any of the lists.
- [`complement`](complement.md) — the sorted distinct elements of `all` that occur in none of the other lists.
- [`intersection`](intersection.md) — the sorted distinct elements common to all the lists.
- [`sow`](sow.md) — records x in the innermost enclosing `reap` and returns x.

## Combinatorics

- [`subsets`](subsets.md) — all sublists (in position order), from the empty one to the whole list.
- [`permutations`](permutations.md) — all distinct orderings of list, in lexicographic order of positions.
- [`integerPartitions`](integerPartitions.md) — all partitions of n into positive parts, each in decreasing order.
- [`tuples`](tuples.md) — all lists of n elements chosen from list with repetition, in lexicographic order.

## Parts and heads

- [`part`](part.md) — the i-th part of a list or expression (1-based; negative i counts from the end).
- [`first`](first.md) — the first element of list (or the first term or factor of a sum or product).
- [`last`](last.md) — the last element of list (or the last term or factor of a sum or product).
- [`rest`](rest.md) — list without its first element.
- [`most`](most.md) — list without its last element.
- [`take`](take.md) — the first n elements of list.
- [`drop`](drop.md) — list without its first n elements.
- [`length`](length.md) — the number of elements of a list, or of arguments of an expression (0 for an atom).
- [`dimensions`](dimensions.md) — the list {n1, n2, ...} of the sizes of a nested list along each level.
- [`span`](span.md) — the parts i through j, for use as an index in `part`.
- [`lhs`](lhs.md) — the left-hand side of an equation or rule; any other expression is returned unchanged.
- [`rhs`](rhs.md) — the right-hand side of an equation or rule; any other expression is returned unchanged.
- [`op`](op.md) — the operator g -> f(g) from a function f (a pure function or a name), usable in sums, products and powers.
- [`headQ`](headQ.md) — true when the head of expr is the named head (a string).
- [`listQ`](listQ.md) — true when e is a list.
