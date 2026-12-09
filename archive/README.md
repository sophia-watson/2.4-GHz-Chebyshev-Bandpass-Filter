# Archive

These files were replaced during fabrication and are kept only for reference.

`v1-ro4350b-gerbers/` is the first RO4350B Gerber set. Each conductor is drawn as separate touching rectangles, and the input and output feeds run all the way to the board edge. Makera Studio rejects both with a "shapes intersect" error.

`v2-milling/` holds the second revision of the top copper for each substrate. Each conductor is merged into one outline, but the feeds still reach the board edge. Version 3 stops them 0.5 mm short. Version 3, the one actually milled, is in `milling/<substrate>/` and matches `gerbers/<substrate>/` exactly.
