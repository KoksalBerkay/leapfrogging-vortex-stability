// Fixed-point interval arithmetic in units of 2^-52. Only the fixed dyadic grids below are supported.
function lfVerifyExact(o = {}) {
  const order = 5,
    N = 32,
    M = o.M ?? 2,
    K = o.K ?? 64;
  const start = o.start ?? 0,
    stop = o.stop ?? 0.25,
    cut = o.cut ?? 0,
    goal = o.goal || "all";
  const B = 52n,
    S = 1n << B,
    W = Number(S),
    S2 = S * S;
  const floorP = (x) => x >> B,
    ceilP = (x) => -(-x >> B);
  const ex = (x) => {
      let q = BigInt(x * W);
      return [q, q];
    },
    z = ex(0),
    one = ex(1);
  const abs = (a) => (-a[0] > a[1] ? -a[0] : a[1]);
  const add = (a, b) =>
    a === z ? b : b === z ? a : [a[0] + b[0], a[1] + b[1]];
  const neg = (a) => (a === z ? a : [-a[1], -a[0]]),
    sub = (a, b) => add(a, neg(b));
  function mul(a, b) {
    if (a === z || b === z) return z;
    if (a === one) return b;
    if (b === one) return a;
    const P = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]];
    let l = P[0],
      r = l;
    for (const x of P) {
      if (x < l) l = x;
      if (x > r) r = x;
    }
    return [floorP(l), ceilP(r)];
  }
  function div(a, b) {
    if (b[0] <= 0n) throw Error("bad division " + b);
    if (a === z) return z;
    if (b === one) return a;
    return mul(a, [S2 / b[1], (S2 + b[0] - 1n) / b[0]]);
  }
  function isqrt(n) {
    if (n < 2n) return n;
    let x = 1n << BigInt((n.toString(2).length + 1) >> 1);
    for (;;) {
      let y = (x + n / x) >> 1n;
      if (y >= x) return x;
      x = y;
    }
  }
  function sqrt(a) {
    if (a[0] <= 0n) throw Error("bad radical " + a);
    let l = isqrt(a[0] * S),
      r = isqrt(a[1] * S);
    if (r * r < a[1] * S) r += 1n;
    return [l, r];
  }
  const MU = (a, b) => ceilP(a * b),
    DU = (a, b) => (a * S + b - 1n) / b;

  // Parameter jets, with coefficient j equal to the j-th derivative divided by j!.
  const jet0 = () => Array(M + 1).fill(z);
  const Jc = (x) => [x, ...Array(M).fill(z)];
  const jz = Jc(z),
    jo = Jc(one);
  const jadd = (a, b) => a.map((x, i) => add(x, b[i])),
    jneg = (a) => a.map(neg),
    jsub = (a, b) => jadd(a, jneg(b));
  function jmul(a, b) {
    let C = jet0();
    for (let i = 0; i <= M; i++)
      for (let j = 0; j <= i; j++) C[i] = add(C[i], mul(a[j], b[i - j]));
    return C;
  }
  function jdiv(a, b) {
    let C = jet0();
    for (let i = 0; i <= M; i++) {
      let s = a[i];
      for (let j = 1; j <= i; j++) s = sub(s, mul(b[j], C[i - j]));
      C[i] = div(s, b[0]);
    }
    return C;
  }
  function jsqrt(a) {
    let C = jet0();
    C[0] = sqrt(a[0]);
    const den = add(C[0], C[0]);
    for (let i = 1; i <= M; i++) {
      let s = a[i];
      for (let j = 1; j < i; j++) s = sub(s, mul(C[j], C[i - j]));
      C[i] = div(s, den);
    }
    return C;
  }

  // Time jets have parameter jets as coefficients.
  const sz = () => Array(order + 2).fill(jz),
    Sc = (x) => [Jc(ex(x)), ...Array(order + 1).fill(jz)];
  const sadd = (a, b) => a.map((x, i) => jadd(x, b[i])),
    sneg = (a) => a.map(jneg),
    ssub = (a, b) => sadd(a, sneg(b));
  function smul(a, b) {
    let C = sz();
    for (let i = 0; i <= order + 1; i++)
      for (let j = 0; j <= i; j++) C[i] = jadd(C[i], jmul(a[j], b[i - j]));
    return C;
  }
  function sdiv(a, b) {
    let C = sz();
    for (let i = 0; i <= order + 1; i++) {
      let s = a[i];
      for (let j = 1; j <= i; j++) s = jsub(s, jmul(b[j], C[i - j]));
      C[i] = jdiv(s, b[0]);
    }
    return C;
  }
  function ssqrt(a) {
    let C = sz();
    C[0] = jsqrt(a[0]);
    const den = jadd(C[0], C[0]);
    for (let i = 1; i <= order + 1; i++) {
      let s = a[i];
      for (let j = 1; j < i; j++) s = jsub(s, jmul(C[j], C[i - j]));
      C[i] = jdiv(s, den);
    }
    return C;
  }

  // Matrices use row-major order. mn bounds a row-sum norm.
  const matId = [jo, jz, jz, jo],
    matZ = [jz, jz, jz, jz],
    md = (A, i) => A.map((a) => a.map((x) => div(x, ex(i))));
  const ma = (a, b) => a.map((x, i) => jadd(x, b[i]));
  const mm = (a, b) => [
    jadd(jmul(a[0], b[0]), jmul(a[1], b[2])),
    jadd(jmul(a[0], b[1]), jmul(a[1], b[3])),
    jadd(jmul(a[2], b[0]), jmul(a[3], b[2])),
    jadd(jmul(a[2], b[1]), jmul(a[3], b[3])),
  ];
  const mn = (A, j) => {
    const a = abs(A[0][j]) + abs(A[1][j]),
      b = abs(A[2][j]) + abs(A[3][j]);
    return a > b ? a : b;
  };

  // Chart 0 uses t = tan(theta). Chart 1 advances in 1 - t with t = cot(theta).
  function coeff(H, T, part) {
    let h = sz(),
      t = sz();
    h[0] = Jc(H);
    if (M) h[0][1] = one;
    t[0] = Jc(T);
    t[1] = Jc(ex(part === 0 ? 1 : -1));
    const S1 = Sc(1),
      S2 = Sc(2),
      S4 = Sc(4),
      tt = smul(t, t),
      den = sadd(S1, tt),
      c = sdiv(part === 0 ? ssub(S1, tt) : ssub(tt, S1), den),
      s = sdiv(smul(S2, t), den),
      hpH = smul(S2, h),
      r = sadd(hpH, c),
      D = ssqrt(sadd(S1, smul(smul(S4, h), sadd(h, c))));
    const P = smul(S4, h),
      pp = sadd(S1, c),
      pm = ssub(S1, c);
    const b0 = part === 0 ? sdiv(pp, sadd(D, r)) : sdiv(ssub(D, r), pm);
    const c0 = part === 0 ? sdiv(sadd(D, r), pp) : sdiv(pm, ssub(D, r));
    const adj = smul(D, den);
    const b = sdiv(ssub(smul(sadd(P, S1), b0), pp), adj);
    const f = sdiv(sadd(smul(ssub(P, S1), c0), pm), adj);
    const a = sdiv(sneg(s), adj);
    return a.map((v, i) => [v, b[i], f[i], jneg(v)]);
  }

  // Normalized time derivatives of a local flow starting at the identity.
  function recurrence(A, ord) {
    let F = [matId];
    for (let i = 0; i < ord; i++) {
      let R = matZ;
      for (let j = 0; j <= i; j++) R = ma(R, mm(A[j], F[i - j]));
      F.push(md(R, i + 1));
    }
    return F;
  }
  function integrate(H) {
    let F = matId;
    for (let p = 0; p < 2; p++) {
      let step = p === 0 ? 1 / N : (1 - cut) / N;
      if (!Number.isInteger(step * 2 ** 40)) throw Error("nondyadic step");
      for (let i = 0; i < N; i++) {
        const t = p === 0 ? i * step : 1 - i * step;
        let P = recurrence(coeff(H, ex(t), p), order),
          A = coeff(
            H,
            p === 0 ? [ex(t)[0], ex(t + step)[0]] : [ex(t - step)[0], ex(t)[0]],
            p,
          );

        // Enclose the sixth coefficient at every possible center in the step.
        let R = recurrence(A, order + 1).at(-1);
        let st = ex(step)[0],
          x = MU(st, mn(A[0], 0));
        if (x >= S) throw Error("step too large");

        // Upper bounds for normalized parameter derivatives of the local flow.
        let f = [DU(S, S - x)],
          a = 0n;
        if (M >= 1) {
          a = MU(st, mn(A[0], 1));
          f[1] = MU(f[0], a);
        }
        if (M >= 2) f[2] = MU(f[0], MU(st, mn(A[0], 2)) + (MU(a, a) + 1n) / 2n);
        let dt = S,
          E = matId;
        for (let k = 1; k <= order; k++) {
          let c = dt * st;
          if (c % S !== 0n) throw Error("step power not exact");
          dt = c / S;
          E = ma(
            E,
            P[k].map((p) => p.map((x) => mul(x, [dt, dt]))),
          );
        }

        // Include every product in the parameter jet of the integral remainder.
        let errs = f.map((_, j) => {
          let b = 0n;
          for (let k = 0; k <= j; k++) b += MU(mn(R, k), f[j - k]);
          return MU(b, MU(dt, st));
        });
        E = E.map((q) => q.map((x, j) => add(x, [-errs[j], errs[j]])));
        F = mm(E, F);
      }
    }
    return F;
  }
  let bounds = {},
    count = 0;
  function test(l, r) {
    let F = integrate([ex(l)[0], ex(r)[0]]);
    const low = goal === "all";
    const out = low
      ? [F[0][2], F[1][0], F[2][1], F[3][0]]
      : [F[0][0], F[1][0], F[2][0], F[3][0]];

    // Strict rational thresholds in thousandths. The lower-range order is A″/2, B, C′, D.
    const minimum = low
      ? [17780n, 984n, 5820n, 3120n]
      : [560n, 96n, 590n, 1620n];
    out.forEach((v, i) => {
      if (v[0] * 1000n <= minimum[i] * S)
        throw Error("certificate failed " + [l, r, i]);
      if (bounds[i] === undefined || v[0] < bounds[i]) bounds[i] = v[0];
    });
    count++;
  }
  for (let j = 0; j < K; j++) {
    let l = start + ((stop - start) * j) / K,
      r = start + ((stop - start) * (j + 1)) / K;
    test(l, r);
  }
  return {
    start,
    stop,
    count,
    labels: goal === "all" ? ["A_hh/2", "B", "C_h", "D"] : ["A", "B", "C", "D"],
    bounds: Object.values(bounds).map((v) => Number(v) / W),
  };
}
for (let i = 0; i < 4; i++)
  console.log(lfVerifyExact({ K: 32, start: i / 16, stop: (i + 1) / 16 }));
console.log(
  lfVerifyExact({
    K: 64,
    start: 1 / 4,
    stop: 1 / 2,
    cut: 1 / 2,
    M: 0,
    goal: "hi",
  }),
);
