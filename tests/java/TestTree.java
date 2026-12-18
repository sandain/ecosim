
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;

import org.junit.Before;
import org.junit.After;
import org.junit.Test;
import org.junit.Ignore;
import org.junit.runner.RunWith;
import org.junit.runners.JUnit4;

import ecosim.Binning;
import ecosim.BinLevel;
import ecosim.MainVariables;
import ecosim.tree.Tree;
import ecosim.tree.Node;
import ecosim.tree.InvalidTreeException;

public class TestTree {

    @Before
    public void setup () throws InvalidTreeException {
        File treeFile = new File (
            "build/tests/java/assets/TestTree.nwk"
        );
        tree = new Tree (treeFile);
    }

    @Test
    public void testIsValid () {
        assertEquals (
            "Invalid tree.",
            true,
            tree.isValid ()
        );
    }

    @Test
    public void testToString () {
        assertEquals (
            "Tree mismatch.",
            testTree,
            tree.toString ()
        );
    }

    @Test
    public void testCompareTo () throws InvalidTreeException {
        Tree a = new Tree (testTree);
        assertEquals (
            "Tree mismatch.",
            0,
            a.compareTo (tree)
        );
    }

    @Test
    public void testReroot () throws InvalidTreeException {
        Tree a = new Tree (testTree);
        Tree b = new Tree (
            "(B:0.1,(A:0.1,((C:0.1,D:0.1):0.2,E:0.8):0.1):0.1):0.0;"
        );
        Tree c = new Tree (
            "((((A:0.1,B:0.2):0.1,E:0.8):0.2,D:0.1):0.05,C:0.05):0.0;"
        );
        a.reroot ("B");
        assertEquals (
            "Rerooted tree mismatch.",
            0,
            a.compareTo (b)
        );
        a.reroot ("C");
        assertEquals (
            "Rerooted tree mismatch.",
            0,
            a.compareTo (c)
        );
        a.reroot ("E");
        assertEquals (
            "Rerooted tree mismatch.",
            0,
            a.compareTo (tree)
        );
    }

    @Test
    public void testGetOutgroup () throws InvalidTreeException {
        Tree a = new Tree (testTree);
        assertNull ("Outgroup found before rerooting.", a.getOutgroup ());
        Node e = a.getDescendant ("E");
        a.reroot (e);
        assertSame ("Outgroup mismatch.", e, a.getOutgroup ());
    }

    @Test
    public void testGetRoot () {
        Node root = tree.getRoot ();
        assertEquals (
            "Invalid root node.",
            true,
            root.isRootNode ()
        );
    }

    @Test
    public void testRemoveDescendant () throws InvalidTreeException {
        Tree a = new Tree (testTree);
        Tree b = new Tree (
            "(((C:0.1,D:0.1):0.2,B:0.3):0.3,E:0.5):0.0;"
        );
        a.removeDescendant ("A");
        assertEquals (
            "Remove descendant failed:\n" +
            a.toString () + "\n" + b.toString () + "\n",
            0,
            a.compareTo (b)
        );
    }

    @Test
    public void testRemoveOutgroup () throws InvalidTreeException {
        Tree a = new Tree (testTree);
        Tree b = new Tree (
            "((A:0.1,B:0.2):0.1,(C:0.1,D:0.1):0.2):0.3;"
        );
        a.removeDescendant ("E");
        assertEquals (
            "Remove outgroup failed:\n" +
            a.toString () + "\n" + b.toString () + "\n",
            0,
            a.compareTo (b)
        );
    }

    @Test
    public void testRemoveInternalNode () throws InvalidTreeException {
        Tree a = new Tree (testTree);
        Tree b = new Tree (
            "((C:0.10000,D:0.10000):0.50000,E:0.50000):0.00000;"
        );
        Node x = a.getDescendant ("A").getParent ();
        Node y = x.getParent ();
        y.removeChild (x);
        assertEquals (
            "Remove internal node failed:\n" +
            a.toString () + "\n" + b.toString () + "\n",
            0,
            a.compareTo (b)
        );
    }

    @Test
    public void testSplitNumberOfTrees () throws InvalidTreeException {
        // There is one sub-tree for each bin.
        Tree a = binningTree ();
        for (BinLevel bin: bins (a)) {
            assertEquals (
                "Unexpected number of sub-trees at " + bin.getCrit () + ".",
                (int)bin.getLevel (), a.split (bin.getCrit ()).size ()
            );
        }
    }

    @Test
    public void testSplitLeafNodes () throws InvalidTreeException {
        // Every leaf node other than the outgroup is in exactly one
        // sub-tree.
        Tree a = binningTree ();
        ArrayList<String> expected = leafNames (a);
        for (BinLevel bin: bins (a)) {
            ArrayList<String> names = new ArrayList<String> ();
            for (Tree subtree: a.split (bin.getCrit ())) {
                names.addAll (leafNames (subtree));
            }
            Collections.sort (names);
            assertEquals (
                "Unexpected leaf nodes at " + bin.getCrit () + ".",
                expected, names
            );
        }
    }

    @Test
    public void testSplitOutgroup () throws InvalidTreeException {
        // Each sub-tree has one copy of the outgroup, so that its size less
        // the outgroup is the number of leaf nodes in its bin.
        Tree a = binningTree ();
        for (BinLevel bin: bins (a)) {
            for (Tree subtree: a.split (bin.getCrit ())) {
                int outgroups = 0;
                for (Node node: subtree.getDescendants ()) {
                    if (node.isOutgroup ()) {
                        outgroups ++;
                        assertEquals (
                            "Outgroup mismatch.", "E", node.getName ()
                        );
                    }
                }
                assertEquals ("Unexpected outgroups.", 1, outgroups);
                assertEquals (
                    "Size mismatch.",
                    leafNames (subtree).size () + 1, subtree.size ()
                );
            }
        }
    }

    @Test
    public void testSplitDistances () throws InvalidTreeException {
        // The distances from each leaf node to the root, and so to the
        // outgroup, are the same as in the tree being split.
        Tree a = binningTree ();
        HashMap<String, Double> expected = new HashMap<String, Double> ();
        for (Node node: a.getDescendants ()) {
            if (node.isLeafNode ()) {
                expected.put (node.getName (), node.distanceFromRootNode ());
            }
        }
        for (BinLevel bin: bins (a)) {
            for (Tree subtree: a.split (bin.getCrit ())) {
                for (Node node: subtree.getDescendants ()) {
                    if (! node.isLeafNode ()) continue;
                    assertEquals (
                        "Distance mismatch for " + node.getName () + ".",
                        expected.get (node.getName ()),
                        node.distanceFromRootNode (), MainVariables.EPSILON
                    );
                }
            }
        }
    }

    @Test
    public void testSplitNoOutgroup () throws InvalidTreeException {
        // A tree without an outgroup is split into copies of its bins.
        Tree a = new Tree (binningTestTree);
        for (BinLevel bin: bins (a)) {
            ArrayList<Tree> trees = a.split (bin.getCrit ());
            assertEquals (
                "Unexpected number of sub-trees at " + bin.getCrit () + ".",
                (int)bin.getLevel (), trees.size ()
            );
            int leaves = 0;
            for (Tree subtree: trees) {
                assertNotNull ("Sub-tree has no root.", subtree.getRoot ());
                assertNull (
                    "Sub-tree root has a parent.",
                    subtree.getRoot ().getParent ()
                );
                leaves += leafNames (subtree).size ();
            }
            assertEquals ("Unexpected leaf nodes.", 5, leaves);
        }
    }

    @Test
    public void testSplitOriginalUnchanged () throws InvalidTreeException {
        // Splitting does not change the tree being split.
        Tree a = binningTree ();
        String before = a.toString ();
        for (BinLevel bin: bins (a)) {
            a.split (bin.getCrit ());
        }
        assertEquals ("Tree changed.", before, a.toString ());
        assertTrue ("Outgroup lost.", a.getDescendant ("E").isOutgroup ());
    }


    @Test
    public void testLastCommonAncestor () {
        ArrayList<String> clade = new ArrayList<String> (
            Arrays.asList ("A","B","C","D","E")
        );
        assertEquals (
            "Last common ancestor failed, root not found.",
            tree.getRoot (),
            tree.lastCommonAncestor (clade)
        );
    }

    /**
     *  Returns the binning test tree rerooted on its outgroup E.  Its leaf
     *  nodes A to D are in one bin at the lower bin levels, and in up to
     *  four bins at the higher ones.
     *
     *  @return The tree.
     */
    private Tree binningTree () throws InvalidTreeException {
        Tree a = new Tree (binningTestTree);
        a.reroot ("E");
        return a;
    }

    /**
     *  Returns the bin levels of a tree.
     *
     *  @param a The tree.
     *  @return The bin levels.
     */
    private ArrayList<BinLevel> bins (Tree a) {
        Binning binning = new Binning (a);
        binning.run ();
        return binning.getBins ();
    }

    /**
     *  Returns the sorted names of the leaf nodes of a tree, not counting
     *  the outgroup.
     *
     *  @param a The tree.
     *  @return The names.
     */
    private ArrayList<String> leafNames (Tree a) {
        ArrayList<String> names = new ArrayList<String> ();
        for (Node node: a.getDescendants ()) {
            if (node.isLeafNode () && ! node.isOutgroup ()) {
                names.add (node.getName ());
            }
        }
        Collections.sort (names);
        return names;
    }

    private Tree tree;

    //       ┌─ A
    //     ┌─┤
    //     │ └── B
    // ┌───┤
    // │   │  ┌─ C
    // │   └──┤
    // │      └─ D
    // │
    // └───── E
    private final String testTree =
        "(((A:0.10000,B:0.20000):0.10000,(C:0.10000,D:0.10000):0.20000" +
        "):0.30000,E:0.50000):0.00000;";

    private final String binningTestTree =
        "((((A:0.0012,B:0.0012):0.002,C:0.0032):0.01,D:0.0132):0.03," +
        "E:0.0432);";

}
