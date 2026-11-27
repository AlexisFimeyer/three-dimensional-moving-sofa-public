# A larger 3D moving sofa

This construction uses the unit-square snake corridor with clear middle length 4 and free final orientation. Both turns use one motion, with the second obtained by applying the corridor congruence exactly. The released double screw in Shane Fan's paper uses separately exported versions of the two turns.

Run the verifier with Python 3 and a C++17 compiler. It takes no Python packages and uses the included pose data.

    python3 verify.py
    python3 verify.py 16384
    python3 verify.py --strips-only
    python3 verify.py --refinement-only
    python3 verify.py --boundary-only
    python3 verify.py --fixed-upper

The 16384 grid component contains 391,890,055 prisms. The new certificate counts 1,198,597 strip prisms and 222,540,738 extending prisms in 2048 refined interior rows. Its exact volume is 2223916229623391267/1152921504606846976, giving a lower bound of **1.928939846066**. The increment over the previous volume is 22999583193445/2305843009213693952 cubic units.

The strips-only and refinement-only modes check the respective additions and their connections at grid size 16384. The certificate reuses the recorded regular grid count. The boundary-only mode checks the earlier polygonal prisms. The two types of boundary additions overlap, so the full verifier takes the larger boundary contribution. The interior refinement is disjoint from both. Geometric tests use floating point with explicit clearance margins. Volume calculations use integers and exact fractions.

## The rigid motion

Each row of [turn.csv](turn.csv) gives a translation scaled by $2^{51}$ and a quaternion in $(x,y,z,w)$ order. Divide the translation entries by $2^{51}$ and normalize the quaternion. Between rows, interpolate translations linearly and rotate at constant angular speed about the relative rotation axis. This defines the first turn $\eta$. It starts at $p\mapsto p+(\alpha,0,0)$ and ends at $p\mapsto\Lambda p+(0,\beta,0)$, where $\alpha$ and $\beta$ are the indicated translations in the CSV and $\Lambda(x,y,z)=(z,x,y)$.

The full motion is the following concatenation.

1. Slide from $(-3,0,0)$ to $(\alpha,0,0)$ with orientation $I$.
2. Follow $\eta$.
3. Slide with orientation $\Lambda$ from $(0,\beta,0)$ to $(0,\alpha+5,0)$.
4. Follow $T\circ\eta$, where $T(x,y,z)=(z,x+5,y)$.
5. Lift with orientation $\Lambda^2$ from $(0,5,\beta)$ to $(0,5,9.2)$.

The first-turn corridor $C_1$ is the union of the boxes $[-5,1]\times[0,1]^2$ and $[0,1]\times[0,5]\times[0,1]$. Its image under $T$ lies inside the snake corridor. The connecting slides stay in convex boxes and the final lift follows the exit arm. This uses Proposition 3 in the source paper.

## Volume and connectivity

For each $1/n$ by $1/n$ square in the body-frame $yz$-plane, the verifier constructs a finite union of admissible $x$-intervals. Each interval times its square is a closed rectangular prism.

- On each time step, rotating points in the reference block $Q=[-4,0]\times[0,1]^2$ depart from the chord between their endpoint positions by at most $4.25\theta^2/8$, where $\theta$ is the relative rotation angle. Linear translation cancels out of the error.
- The verifier bounds the six outer walls for the entire square using the extrema of their affine functions at the two endpoint poses, with a margin for the chord error. At the inside corner, it uses a lower bound $ax+c$ on world $x$ and an upper bound $bx+d$ on world $y-1$. The coefficients vary linearly over the chord. Positive slopes $a,b$ give a potentially forbidden interval $(-d/b,-c/a)$.
- The sign of $ad-bc$ controls whether that interval is empty. Its quadratic Bernstein coefficients allow the verifier to discard empty time ranges and subdivide ambiguous ranges. Each fraction is monotone because its numerator and positive denominator are affine. The endpoint extrema therefore bound the forbidden interval between poses.
- The verifier subtracts these forbidden intervals and rounds the retained endpoints inward to multiples of $2^{-28}$. It sums the prism volumes with integers and joins prisms whose intervals overlap across adjacent grid squares. The witness bridge's anchor belongs to the reported component.

The geometric checks use floating-point arithmetic with explicit margins. The volume and the component sum are integer counts.

## Boundary strips

The regular grid excludes its outer rows because of the positive wall allowance. Subdivide each outer cell into 32 sub-cells along the wall normal and omit the corner cells. The sub-cells touching a wall fail the positive margin and contribute nothing; the others are enclosed individually. For a rectangular cell the wall support correction is the sum of each transverse half-width times the absolute value of the corresponding component of the normal. The new prisms use twenty-four subintervals per pose step, and their interior neighbors use the original three. Scan each outer column from the regular cell toward the wall. Retain an added prism only if its closed x interval overlaps a retained interval in the immediately adjacent layer. Each retained prism has a chain of face contacts to the regular grid component.

## Interior refinement

Quarter the interior transverse cells in body-y rows n/2 through n/2+n/8-1. Use the same three-way temporal subdivision as the regular grid. Each counted refined prism intersects a regular prism within its parent cell. Subtract the longitudinal overlap with all regular prisms in that cell before summing. No refined prism enters the outer rows.

## Boundary prisms and their connections

The entry and first-turn terminal poses exclude the outer grid rows in body z and y, respectively, because of the verifier's positive wall allowance. The four convex footprints in boundary.csv use signed integers scaled by 4096. The first coordinate is body x and the second is the remaining transverse coordinate. Face labels give the fixed transverse coordinate and wall value. The inner distance on faces y0, y1, z0, z1 is respectively 5, 11, 20, 24 units of 2^-20. Each prism extends from that distance through 1/4096. Only the portion in the excluded row is counted.

The verifier checks strict convexity, cyclic order and cross-face separation. It checks every vertex on both caps together with the common anchor against a single corridor box at both ends of each interpolation subinterval. The minimum surplus over the chord error is greater than 0.00000148. The total footprint area is 26151821/33554432. The checked convex hulls connect the prisms to the grid component, or a segment in each hull can be used to give an exact-volume representative.

## Upper bound for the fixed first turn

The fixed-upper mode takes the union of outward-rounded intervals that
might satisfy the corridor constraints at the sampled poses. A point
discarded at any sample cannot belong to the continuous swept set.
This bounds the volume of that set by 544278620156817/281474976710656.

## Strict improvement over the released motion

Fan reports 1.918910558 after an exact recount for the released double screw and 1.923975 from a finer subdivision of the same motion. The connected-prism result exceeds both figures. The following comparison also establishes a strict gain for connected bodies carried by the released motion, independently of those discretizations.

Let $B$ be a compact connected subset of $Q$ carried by the released pose list under constant-axis interpolation. Set $\delta=2^{-40}$, $s=1-\delta$, and $b=(0,\tfrac12,\tfrac12)$. Then $sB+\delta b$ fits the new motion.

Restrict the published motion to the first turn, starting at the midpoint of rows 299 and 300 and ending at the midpoint of rows 871 and 872, with zero-based row indices. Throughout this segment any surviving point in $Q$ is in $C_1$. The translation in $x$ is at least $-0.01$ and every body point has norm less than 4.25, so world $x>-5$. The translation in $y$ is below 3.22. The first component of the world $y$-row of the rotation is above $-0.01$ at knots and each rotation step is under 0.041 radians. Thus world $y<3.22+4(0.051)+\sqrt{2}<5$.

Contract each world box toward $(\tfrac12,\tfrac12,\tfrac12)$ by the factor $s$. This leaves clearance at least $\delta/2$ to every face of the witnessing box. The rational candidate knots approximate the contracted motion and give the exact endpoint orientations. The verifier checks that the quaternion difference at the knots is below $5\times10^{-15}$ and the translation difference is below $4\times10^{-15}$. For these short unit-quaternion arcs, the interpolated quaternion error is below twice the maximum endpoint error. In the SLERP formula the coefficients $\sin(u\vartheta)/\sin\vartheta$ and $\sin((1-u)\vartheta)/\sin\vartheta$ sum to less than 1.001, and each coefficient has derivative of magnitude less than 0.015 in the quaternion angle $\vartheta<0.021$. The endpoint errors can perturb $\vartheta$ by at most four times the maximum endpoint error. Including the chord error of the contracting translation, the world-point deviation is below $\delta/2$. Reusing the turn via $T$ preserves the scaled body through both corners.

The verifier exhibits a parallelepiped of volume $1.634732208\times10^{-10}$ that travels with the new motion. Its inverse image under $p\mapsto sp+\delta b$ has world $y>6.000001$ at released pose 1202. This is outside the hallway wall at $y=6$, so the parallelepiped is disjoint from $sB+\delta b$. Its convex hull with the bridge anchor travels through the new motion and intersects the certified prism body.

The prism body also intersects $sB+\delta b$ for every $B$ of volume at least 1.9189. Their volumes sum to more than $\beta<3.22$, while the entire new swept set lies in $[-\beta,0]\times[0,1]^2$ by the final pose of $\eta$. Their union with the bridge and the witness is compact and connected. Its volume exceeds $\operatorname{vol}(B)$ by at least

$$
1.634732208\times10^{-10}-4(1-s^3)>1.52\times10^{-10}.
$$

The factor 4 is the volume of $Q$. This comparison uses free final orientation and the continuous interpolation of Fan's independent certifier.

## Source and license

[baseline.npy](baseline.npy) is the unmodified published paths/double_screw.npy by Shane Fan. [turn.csv](turn.csv) adapts the first turn with a tiny homothetic contraction, exact endpoint rotations, and rational pose coordinates. The original and adapted pose tables are provided under CC BY 4.0. [Source repository at the verified commit](https://github.com/shane-fan/sofa3d-snake-corridor/tree/ea2a23b2b136fb3e616d8fdb9507e42f916f76b8), [CC BY 4.0 license](https://creativecommons.org/licenses/by/4.0/).
