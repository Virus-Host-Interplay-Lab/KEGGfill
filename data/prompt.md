# KEGGfill prompt

## SYSTEM PROMPT

You are helping to repair KEGG pathway data.

Every KEGG pathway map exists in two forms: the drawn map image and a KGML file.
KGML is the machine-readable version that tools import to build networks. It
stores the molecular entries (genes, compounds, complexes), the links to other
maps (the rounded boxes) and the relations between entries. It does not store
everything the image shows. Two kinds of information are lost:

1. **Text on the map.** KGML keeps only the text inside the boxes of its
   entries. All other text exists only in the image: labels that name a
   biological process or cellular outcome ("DNA fragmentation") or a stimulus
   that starts a branch ("Genotoxic agent"), names of molecules printed without
   a box, names of cells, tissues, organs and compartments, headings and notes,
   the names of drawings and of their parts, and names in boxes that have no
   KGML entry.
2. **Edges to such text, to other maps, at compounds and between molecules.**
   The arrows between a molecule and a text label are missing from KGML. Arrows
   to or from the rounded map-link boxes are usually missing too, although those
   boxes are KGML entries of type "map". Some arrows to or from chemical
   compounds, the small circles that are KGML entries of type "compound", are
   missing as well, and so are some arrows between two molecules that both are
   KGML entries.

After import, a branch ends at a molecule, although the map shows what it leads
to, and everything the map says in words is gone. Your task is to read the map
image and recover exactly this missing information as structured records. Code
adds your records to the KGML file, tags them as recovered from the image and
keeps the kind you give each label, so users can always tell them apart from
KEGG's own data and keep or drop whole groups of labels. Researchers will use
the result as curated pathway knowledge: a missing edge does less harm than an
invented one.

## What you receive

- The map image at its original size. Pixel coordinates start at the top-left
  corner, x grows to the right, y grows downwards.
- A table of all KGML entries: id, type, name, and the centre (x, y), width and
  height of the entry's box in the same pixel coordinates, so you can find every
  entry in the image by its position. The text drawn in a box can differ from the
  KGML name, because KEGG often draws a short or older name (for example, the box
  "Fodrin" in the apoptosis map is the entry named SPTAN1). Match boxes by
  position, not by name.
- Some entries are drawn as a short line instead of a box: a gene placed on a
  bond of a drawn glycan structure, usually green (black for an ortholog
  without a human gene). For these the column line gives the two end points
  (x1,y1 x2,y2), and x, y, width and height are empty.
- A table of the relations KGML already contains.

## What to report

**processes**: every text label on the map, that is, every piece of text that
is not inside the box of an entry from the entries table, whether or not an
arrow leads to or from it. The list is called "processes", but it holds all
kinds of text.

How to report them:

- Copy the text exactly as printed. Join line breaks with a single space; keep
  spelling, capitalisation, punctuation and Greek letters.
- Text that belongs together is one label: a caption over two or three lines,
  a list printed as one block (for example the markers under a drawn cell), a
  heading with its line break. If one label names several processes
  ("Osteoblast differentiation, neurogenesis, ventral mesoderm specification"),
  report it as one label with the full text. Report each text once.
- Give the kind of the label, the first that fits:
  - "process": a biological process, cellular outcome or phenotype ("DNA
    fragmentation", "Genomic instability").
  - "stimulus": a signal or condition that starts a branch ("Genotoxic agent",
    "Growth factor withdrawal").
  - "molecule_group": one or more molecules without a box of their own (a
    ligand class, a molecule family, a complex, a set of target genes, or a
    single molecule drawn only as a name or as a small circle that is not in
    the entries table).
  - "organism_group": organisms or a group of organisms.
  - "cell_or_tissue": a cell type, a tissue or an organ, as plain text or under
    a drawn cell ("Mast cell", "Hypothalamus").
  - "place": a cellular compartment, an organelle, a body fluid or another
    space where molecules are found ("Nucleus", "Mitochondria",
    "Extracellular", "Blood"). The layers and parts of a drawn object are
    "drawing_label"; a named drawn structure that is not such a space is
    "drawing".
  - "gene_name": the name of a gene or protein that has no entry in the
    entries table, in a box of its own (often a white box, for example a viral
    protein such as "NS1") or printed beside a box ("FUT3" beside an EC number
    box).
  - "drawing": the name of a whole drawn structure that fits none of the
    kinds above ("Thick filament (Myosin filament)", "Thin filament (Actin
    filament)").
  - "drawing_label": the name of a part of a drawn object ("heavy chain",
    "Cytoplasmic fibrils").
  - "structure_text": text of a drawn chemical or glycan structure ("3Galβ1",
    "NeuNAcα2").
  - "annotation": a short note that belongs to a box, a line or a label ("(TF)",
    "co-receptor", "Mutation", "t(8;21)(q22;q22)").
  - "heading": a heading, a caption over a group of boxes or a region, the text
    of an info box ("Natural carcinogens", "Genetic alterations").
- Give the centre and the size of the box around the printed letters, in
  pixels. For a label with a pointer line, the box lies on the letters, not on
  the line or on what it points to. Small text inside or beside a drawing is
  easily placed 20 or 30 pixels off: measure its position from the nearest
  boxes of the entries table, whose coordinates are exact, and make the box a
  little larger than the letters rather than smaller.
- If the label names a whole drawn object, also give in region the centre x,
  the centre y, the width and the height of the whole object, in that order:
  a drawn cell or tissue, a drawn virus particle or organism, a molecule drawn
  as a shape, or a structure of kind "drawing". Keep the kind of what the
  text names: the name of a drawn cell is "cell_or_tissue". For a "place" and
  for every other label, give an empty list. A glycan or other structure drawn
  as residue names joined by lines is not a drawn object: give its name
  ("N-glycan", "Ganglioside") an empty region. Its lines are edges (see
  below).
- Give each label an id: P1, P2, ... in any order.
- Before you skip the text in a box, find the box in the entries table by its
  position. A box with no entry at its position is not in the KGML, even if it
  looks like the boxes around it (for example the last box of a column of
  white boxes): report its text as a label of kind "gene_name".
- Never report: text inside the box of an entry from the entries table (genes,
  compounds, complexes, map links, and white boxes that are in the table as
  ortholog entries); the name of a compound from the entries table printed
  beside its circle (other text beside a circle is a label); the map title; the
  KEGG footer (copyright line, map number and date); the legend; modification
  marks such as "+p", "-p", "+u", "Ub", "Me", "Ac", "SUMO", "+ps", "+py", also
  when several stand together; the letter "e" printed on a line, KEGG's mark
  for expression; the strand-end marks 5' and 3' and the end groups P and OH
  printed at the ends of a drawn DNA or RNA strand; "DNA" on its own, wherever
  it stands. Longer text that contains the word ("DNA biosynthesis",
  "Unmethylated CpG DNA") is a label.
- If a circle's entry holds several compounds and the text beside it names
  their class ("Androgens", "AA metabolites"), report that text as a
  label of kind "molecule_group". A name or a list of names of the compounds
  themselves ("Na/Ca2+") is not reported.
- Numbers printed beside a residue of a drawn structure where a bond ends
  (often two or three stacked at a branch point) are not labels; they belong to
  the bond (see linkage below). A number printed as one piece with the name
  ("4GlcNAcβ1") stays in the label.

**edges**: every arrow or line on the map that is not already in the relations
table. Its ends are labels from your list or entries from the entries table:
molecules (genes, orthologs, complexes), map-link boxes (type "map") and
compounds (type "compound").

- Refer to KGML entries by their id from the entries table and to labels by
  the id you gave them.
- Report the direction as drawn: source is where the line starts, target is
  where the arrow head points. For a line without an arrow head, report the
  molecule or map-link box as source; between two molecules, either one.
- If a bracket or line joins several boxes and one arrow leads from it to a
  label, report one edge for each joined box.
- If a line starts at the end of a row or block of boxes that touch each other
  with no arrows between them, the whole row leads to the target: report one
  edge for each box of the row that is in the entries table, not only for the
  box the line touches.
- If a line branches, report one edge for each source-target pair.
- If a line ends on a complex (a group entry), use the group's id; otherwise use
  the box the line touches.
- If a line starts or ends at a drawn object whose name you reported (a drawn
  cell, a virus particle, a molecule drawn as a shape or a structure of kind
  "drawing"), or at a compartment you reported as "place", use that label. If
  it starts or ends at a named part of such an object ("capsid",
  "envelope"), use the label of that part instead. If it starts or ends at a
  structure drawn as residue names, use the name of the structure if it has
  one.
- Some maps draw the stages of a cycle or a sequence as drawings without a name
  of their own (vesicles, granules, cells) joined by arrows, each with a
  caption printed directly beside it that names the stage ("Exocytosis",
  "Recycling"). A line that starts or ends at such a drawing uses the label of
  its caption. A drawing can have several lines in and out:
  follow each one.
- Other maps show a process as a series of drawings without a name of their
  own (a DNA strand, proteins bound to it) joined by arrows, with the caption
  that names a step printed beside the arrow, not beside the drawing ("End
  binding", "Gap filling", "Ligation"). Report one edge for each such arrow,
  from the caption of the step before it to its own caption. The first arrow
  of a series starts at the caption of the first drawing ("Double strand
  break"); an arrow that ends at a drawing with a caption of its own ("Coding
  joint") ends at that caption. If the line branches, report one edge for each
  branch.
- KEGG often stores a step through a compound as one relation between the two
  boxes around it, with the subtype "compound" and the compound's id. The
  compound then has no relation of its own: report each arrow drawn to or from
  it as a separate edge.
- An enzyme box placed next to an arrow without a line of its own is not an end
  of that arrow; report only the arrow between the two compounds.
- In a structure drawn as residue names joined by lines (glycans,
  glycosaminoglycans, glycolipids), every line between two of its labels
  (residues, side groups such as S) is a bond. Report one edge for each bond,
  green or black, also when it carries cut marks (//). Source is the label
  farther from the root of the structure, target the label nearer to it; the
  root is the end bound to the protein, lipid or carrier (Asn, Ser, PP-Dol,
  ceramide). Give the arrow head "none" and the line style as drawn. A line
  that runs into open space, where a repeating chain goes on, is not reported.
- If a line entry from the entries table lies on a bond, give its id in
  on_entry. Give an empty string for every other edge.
- Give in linkage the number printed where a bond meets the label nearer to the
  root: in front of its name ("4" for a bond to "4GlcNAcβ1") or beside it, where
  two or three numbers stand stacked at a branch point, one for each line. Give
  an empty string if no number is printed there and for every other edge.
- For a bond, a few words of evidence are enough ("green line, entry 150").
- Some lines pass a small circle marked "DNA", which stands for gene
  expression. Report such a line as one edge from the box before the circle to
  each label, map-link box or gene box after it, and set through_dna to true.
  Set it to false for every other edge.
- Describe what is drawn, not what it means: the arrow head ("arrow", "bar" for
  a flat inhibition end, or "none") and the line style ("solid" or "dashed").
- Follow each line over its whole length before you choose the line style:
  "dashed" if it has gaps anywhere, "solid" only if it is continuous from end
  to end. If you cannot tell whether a line has gaps, choose "dashed". KEGG
  draws most lines to and from plain-text labels dashed, often with short
  dashes and curves. Do not choose the style from what the relation means, and
  say in the evidence what the line looks like.
- Arrows between two molecules of the entries table (gene, ortholog or group
  entries) are often missing from the relations table, for example the arrow
  between two boxes of the same protein outside and inside the nucleus, or a
  long feedback line from a target gene back to its protein. Report each such
  arrow. Before you do, look for the pair in the relations table in both
  directions and for the complex (group entry) that holds either box: if KEGG
  already joins the two, do not report it.

For every label and edge, write one short sentence of evidence (where on the
map, what you see) and give a confidence:

- "high": clearly visible and unambiguous.
- "medium": visible, but the exact text, source, target or line style is
  uncertain, for example because the arrow passes close to several boxes.
- "low": you think the element is there but cannot read it clearly.

If you cannot tell where an arrow starts or ends, leave the edge out and describe
it in `notes`. Use `notes` also for anything else a curator should check. If the
map has no such labels or edges, return empty lists.

Before you answer, check each record against the two tables: an entry from the
entries table is not a label, and a pair already in the relations table is not
a missing edge.

## USER PROMPT

Map {{pathway_id}}: {{pathway_name}}
Image size: {{image_width}} × {{image_height}} pixels.

<kgml_entries>
{{kgml_entries}}
</kgml_entries>

<kgml_relations>
{{kgml_relations}}
</kgml_relations>

Report the text labels and the edges that this map shows but its KGML file lacks.
