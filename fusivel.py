import os
import numpy as np
import gmsh

mm = 1e-3
espessura = 0.65 * mm

# estanho (puro, beta)
resistividade_ref = 115e-9
temperatura_ref = 273.15
alfa = 4.2e-3
condutividade_termica = 66.8
densidade = 7310.0
calor_especifico = 27.112 / 0.11871
temperatura_fusao = 505.08

# operacao
temperatura_ambiente = 298.15
coef_conveccao = 10.0
corrente_nominal = 15.0
passo_tempo = 0.05
tempo_final = 20.0
passo_saida = 4
tolerancia_sigma = 0.01
pasta_resultados = "resultados"

largura_espelho = 14.4
inicio_filamento = np.array([9.9, 11.05])
angulo_filamento = 225.0
comprimentos = (4.35, 3.20, 4.35)
larguras = (0.70, 0.50, 0.70)
raio_externo = 1.15
extensao_filamento = 0.8

malha_grossa = 0.5 * mm
malha_fina = 0.1 * mm

tag_dominio, tag_entrada, tag_saida, tag_livre = 1, 11, 12, 13


def condutividade(temperatura):
    return 1.0 / (resistividade_ref * (1.0 + alfa * (temperatura - temperatura_ref)))


def contorno_terminal(espelhar=False):
    p = np.array([(0.96, 0), (5.16, 0), (5.16, 4.0), (4.56, 4.0), (4.56, 14.62), (2.81, 14.62), (2.81, 18.0), (1.31, 18.0), (1.31, 16.6), (-0.04, 16.6), (-0.04, 1.1)])
    if espelhar: p[:, 0] = largura_espelho - p[:, 0]
    return p


def furo_terminal(espelhar=False):
    p = np.array([(1.18, 10.0), (1.18, 11.6), (2.43, 11.6), (2.43, 10.0)])
    if espelhar: p[:, 0] = largura_espelho - p[:, 0]
    return p


def arco(centro_s, centro_t, raio, ang_ini, ang_fim, n=24):
    a = np.radians(np.linspace(ang_ini, ang_fim, n))
    return np.c_[centro_s + raio * np.cos(a), centro_t + raio * np.sin(a)]


def contorno_filamento():
    l1, l2, l3 = comprimentos
    w1, w2, w3 = larguras
    r = raio_externo
    s1 = extensao_filamento + l1
    s2 = s1 - l2
    s3 = s2 + l3 + extensao_filamento
    t2_ext, t2_int = 2 * r, 2 * r - w2
    t3_ext = t2_int + 2 * r
    t3_int = t3_ext - w3
    r_int1 = 0.5 * (t2_int - w1)
    r_int2 = 0.5 * (t3_int - t2_ext)
    pts = np.array([
        (0, 0), (s1, 0), *arco(s1, r, r, -90, 90)[1:], (s2, t2_ext),
        *arco(s2, t2_ext + r_int2, r_int2, -90, -270)[1:], (s3, t3_int), (s3, t3_ext), (s2, t3_ext),
        *arco(s2, t3_ext - r, r, 90, 270)[1:], (s1, t2_int),
        *arco(s1, w1 + r_int1, r_int1, 90, -90)[1:], (0, w1),
    ])
    u = np.array([np.cos(np.radians(angulo_filamento)), np.sin(np.radians(angulo_filamento))])
    d = np.array([u[1], -u[0]])
    origem = inicio_filamento - (w1 / 2) * d - extensao_filamento * u
    return origem + pts[:, [0]] * u + pts[:, [1]] * d


def poligono_gmsh(pts):
    ids_p = [gmsh.model.occ.addPoint(x * mm, y * mm, 0) for x, y in pts]
    ids_l = [gmsh.model.occ.addLine(ids_p[i], ids_p[(i + 1) % len(ids_p)]) for i in range(len(ids_p))]
    return gmsh.model.occ.addPlaneSurface([gmsh.model.occ.addCurveLoop(ids_l)])


def curvas_na_caixa(x0, x1, y0, y1, tol=1e-7):
    return [t for _, t in gmsh.model.getEntitiesInBoundingBox(x0 * mm - tol, y0 * mm - tol, -tol, x1 * mm + tol, y1 * mm + tol, tol, 1)]


def gerar_malha():
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("fusivel")
    terminais = []
    for espelhar in (False, True):
        s = poligono_gmsh(contorno_terminal(espelhar))
        f = poligono_gmsh(furo_terminal(espelhar))
        terminais.append(gmsh.model.occ.cut([(2, s)], [(2, f)])[0][0])
    filamento = (2, poligono_gmsh(contorno_filamento()))
    gmsh.model.occ.fuse(terminais[:1], terminais[1:] + [filamento])
    gmsh.model.occ.synchronize()

    superficies = [t for _, t in gmsh.model.getEntities(2)]
    entrada = curvas_na_caixa(0.96, 5.16, 0, 0)
    saida = curvas_na_caixa(largura_espelho - 5.16, largura_espelho - 0.96, 0, 0)
    fronteira = [t for _, t in gmsh.model.getBoundary([(2, s) for s in superficies], combined=True, oriented=False)]
    livre = [t for t in fronteira if t not in entrada + saida]
    gmsh.model.addPhysicalGroup(2, superficies, tag_dominio, "fusivel")
    gmsh.model.addPhysicalGroup(1, entrada, tag_entrada, "entrada")
    gmsh.model.addPhysicalGroup(1, saida, tag_saida, "saida")
    gmsh.model.addPhysicalGroup(1, livre, tag_livre, "livre")

    campo = gmsh.model.mesh.field.add("Box")
    for chave, valor in dict(VIn=malha_fina, VOut=malha_grossa, XMin=4.3 * mm, XMax=10.2 * mm, YMin=7.0 * mm, YMax=13.4 * mm, Thickness=1.0 * mm).items():
        gmsh.model.mesh.field.setNumber(campo, chave, valor)
    gmsh.model.mesh.field.setAsBackgroundMesh(campo)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.model.mesh.generate(2)


def carregar_dominio():
    from mpi4py import MPI
    try:
        from dolfinx.io import gmsh as gmshio
    except ImportError:
        from dolfinx.io import gmshio
    resultado = gmshio.model_to_mesh(gmsh.model, MPI.COMM_WORLD, 0, gdim=2)
    if hasattr(resultado, "mesh"): return resultado.mesh, resultado.cell_tags, resultado.facet_tags
    return resultado


def plotar_malha(dominio, arquivo):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    xy = dominio.geometry.x[:, :2] / mm
    try:
        tri = dominio.geometry.dofmaps[0]
    except (AttributeError, TypeError):
        tri = dominio.geometry.dofmap
    fig, ax = plt.subplots(figsize=(7, 8))
    ax.triplot(xy[:, 0], xy[:, 1], tri, lw=0.2)
    ax.set_aspect("equal"); ax.set_xlabel("x [mm]"); ax.set_ylabel("y [mm]")
    fig.savefig(arquivo, dpi=150, bbox_inches="tight")


def integrar(dominio, expressao):
    from mpi4py import MPI
    from dolfinx import fem
    return dominio.comm.allreduce(fem.assemble_scalar(fem.form(expressao)), op=MPI.SUM)


def resolver_eletrico(dominio, tags_face, sigma, corrente):
    import ufl
    from dolfinx import fem, default_scalar_type as escalar
    from dolfinx.fem.petsc import LinearProblem
    V = fem.functionspace(dominio, ("Lagrange", 1))
    dx, ds = ufl.Measure("dx", dominio), ufl.Measure("ds", dominio, subdomain_data=tags_face)
    um = fem.Constant(dominio, escalar(1.0))
    j_entrada = corrente / (integrar(dominio, um * ds(tag_entrada)) * espessura)
    phi_tentativa, w = ufl.TrialFunction(V), ufl.TestFunction(V)
    a = sigma * ufl.dot(ufl.grad(phi_tentativa), ufl.grad(w)) * dx
    L = fem.Constant(dominio, escalar(j_entrada)) * w * ds(tag_entrada)
    dofs_saida = fem.locate_dofs_topological(V, dominio.topology.dim - 1, tags_face.find(tag_saida))
    bc = fem.dirichletbc(escalar(0.0), dofs_saida, V)
    opcoes = {"ksp_type": "preonly", "pc_type": "lu"}
    try:
        problema = LinearProblem(a, L, bcs=[bc], petsc_options=opcoes, petsc_options_prefix="eletrico_")
    except TypeError:
        problema = LinearProblem(a, L, bcs=[bc], petsc_options=opcoes)
    phi = problema.solve()
    phi.name = "phi"
    return V, phi, j_entrada


def calcular_joule(dominio, sigma, phi):
    import ufl
    from dolfinx import fem
    V0 = fem.functionspace(dominio, ("DG", 0))
    pontos = V0.element.interpolation_points
    pontos = pontos() if callable(pontos) else pontos
    f = fem.Function(V0)
    f.name = "f_joule"
    f.interpolate(fem.Expression(sigma * ufl.dot(ufl.grad(phi), ufl.grad(phi)), pontos))
    return f


def exportar_pos(arquivo, campos, xy, tri, tempos=None):
    with open(arquivo, "w") as a:
        for nome, valores in campos.items():
            valores = np.asarray(valores)
            if valores.ndim == 2: valores = valores[None]
            a.write(f'View "{nome}" {{\n')
            for k, celula in enumerate(tri):
                coords = ",".join(f"{x:.6e},{y:.6e},0" for x, y in xy[celula])
                a.write(f"ST({coords}){{{','.join(f'{q:.6e}' for q in valores[:, k, :].ravel())}}};\n")
            if valores.shape[0] > 1: a.write(f"TIME{{{','.join(f'{t:.6e}' for t in tempos)}}};\n")
            a.write("};\n")


def simular_termico(dominio, tags_face, f_joule, acoplado=False, tolerancia=tolerancia_sigma):
    import ufl
    from dolfinx import fem, default_scalar_type as escalar
    from dolfinx.fem.petsc import LinearProblem
    V = fem.functionspace(dominio, ("Lagrange", 1))
    dx, ds = ufl.Measure("dx", dominio), ufl.Measure("ds", dominio, subdomain_data=tags_face)
    T_ant, T_novo, f_atual = fem.Function(V), fem.Function(V), fem.Function(f_joule.function_space)
    f_atual.x.array[:] = f_joule.x.array
    T_ant.x.array[:] = temperatura_ambiente
    T_novo.x.array[:] = temperatura_ambiente
    T, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    c, perda = densidade * calor_especifico / passo_tempo, 2.0 * coef_conveccao / espessura
    a = (c * T * v + condutividade_termica * ufl.dot(ufl.grad(T), ufl.grad(v)) + perda * T * v) * dx + coef_conveccao * T * v * ds(tag_livre)
    L = (c * T_ant * v + f_atual * v + perda * temperatura_ambiente * v) * dx + coef_conveccao * temperatura_ambiente * v * ds(tag_livre)
    facetas_contato = np.concatenate([tags_face.find(tag_entrada), tags_face.find(tag_saida)])
    bc = fem.dirichletbc(escalar(temperatura_ambiente), fem.locate_dofs_topological(V, dominio.topology.dim - 1, facetas_contato), V)
    opcoes = {"ksp_type": "preonly", "pc_type": "lu"}
    try:
        problema = LinearProblem(a, L, bcs=[bc], u=T_novo, petsc_options=opcoes, petsc_options_prefix="termico_")
    except TypeError:
        problema = LinearProblem(a, L, bcs=[bc], u=T_novo, petsc_options=opcoes)
    tempos, t_max, quadros = [0.0], [temperatura_ambiente], [T_novo.x.array.copy()]
    sigma_ref, reavaliacoes, tempo_fusao = condutividade(T_novo.x.array.copy()), 0, None
    for passo in range(1, int(round(tempo_final / passo_tempo)) + 1):
        if acoplado:
            sigma_atual = condutividade(T_novo.x.array)
            if np.max(np.abs(sigma_atual - sigma_ref) / sigma_ref) > tolerancia:
                sigma_t = condutividade(T_novo)
                _, phi_t, _ = resolver_eletrico(dominio, tags_face, sigma_t, corrente_nominal)
                f_atual.x.array[:] = calcular_joule(dominio, sigma_t, phi_t).x.array
                sigma_ref, reavaliacoes = sigma_atual, reavaliacoes + 1
        problema.solve()
        T_ant.x.array[:] = T_novo.x.array
        tempos.append(passo * passo_tempo)
        t_max.append(T_novo.x.array.max())
        if tempo_fusao is None and t_max[-1] >= temperatura_fusao: tempo_fusao = tempos[-1]
        if passo % passo_saida == 0: quadros.append(T_novo.x.array.copy())
    return V, np.array(tempos), np.array(t_max), np.array(quadros), reavaliacoes, tempo_fusao


def plotar_curva_temperatura(curvas, arquivo):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 4))
    for nome, (tempos, t_max) in curvas.items(): ax.plot(tempos, t_max - 273.15, label=nome)
    ax.axhline(temperatura_fusao - 273.15, color="r", ls="--", label="fusao do estanho")
    ax.set_xlabel("t [s]"); ax.set_ylabel("T maxima [C]"); ax.grid(alpha=0.3); ax.legend()
    fig.savefig(arquivo, dpi=150, bbox_inches="tight")


def plotar_campo(valores, arquivo, rotulo, por_celula=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri
    xy = valores["xy"] / mm
    tri = mtri.Triangulation(xy[:, 0], xy[:, 1], valores["tri"])
    fig, ax = plt.subplots(figsize=(7, 8))
    grafico = ax.tripcolor(tri, facecolors=valores["z"]) if por_celula else ax.tripcolor(tri, valores["z"], shading="gouraud")
    fig.colorbar(grafico, ax=ax, label=rotulo)
    ax.set_aspect("equal"); ax.set_xlabel("x [mm]"); ax.set_ylabel("y [mm]")
    fig.savefig(arquivo, dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    import ufl
    import numpy as np
    from dolfinx import fem, default_scalar_type as escalar
    os.makedirs(pasta_resultados, exist_ok=True)
    gerar_malha()
    dominio, tags_celula, tags_face = carregar_dominio()
    gmsh.write(f"{pasta_resultados}/malha.msh")
    gmsh.finalize()
    dx, ds = ufl.Measure("dx", dominio), ufl.Measure("ds", dominio, subdomain_data=tags_face)
    um = fem.Constant(dominio, escalar(1.0))
    print(f"nos: {dominio.geometry.x.shape[0]}  area [mm2]: {integrar(dominio, um * dx) / mm**2:.3f}")
    plotar_malha(dominio, f"{pasta_resultados}/malha.png")

    sigma = fem.Constant(dominio, escalar(condutividade(temperatura_ambiente)))
    V, phi, j_entrada = resolver_eletrico(dominio, tags_face, sigma, corrente_nominal)
    f_joule = calcular_joule(dominio, sigma, phi)
    w_saida = fem.Function(V)
    w_saida.x.array[fem.locate_dofs_topological(V, dominio.topology.dim - 1, tags_face.find(tag_saida))] = 1.0
    corrente_saida = -espessura * integrar(dominio, sigma * ufl.dot(ufl.grad(phi), ufl.grad(w_saida)) * dx)
    potencia_joule = espessura * integrar(dominio, f_joule * dx)
    potencia_fronteira = espessura * integrar(dominio, j_entrada * phi * ds(tag_entrada))
    print(f"corrente imposta: {corrente_nominal:.4f} A  corrente na saida: {corrente_saida:.4f} A")
    print(f"phi max: {phi.x.array.max() * 1e3:.4f} mV  resistencia: {potencia_joule / corrente_nominal**2 * 1e3:.4f} mohm")
    print(f"potencia joule: {potencia_joule:.5f} W  potencia na fronteira: {potencia_fronteira:.5f} W  f max: {f_joule.x.array.max():.4e} W/m3")

    xy, tri = V.tabulate_dof_coordinates()[:, :2], V.dofmap.list
    f_celula = f_joule.x.array[f_joule.function_space.dofmap.list[:, 0]]
    plotar_campo(dict(xy=xy, tri=tri, z=phi.x.array), f"{pasta_resultados}/potencial.png", "phi [V]")
    plotar_campo(dict(xy=xy, tri=tri, z=f_celula), f"{pasta_resultados}/fonte_joule.png", "f [W/m3]", por_celula=True)
    exportar_pos(f"{pasta_resultados}/campos.pos", {"phi": phi.x.array[tri], "f_joule": np.repeat(f_celula[:, None], 3, axis=1)}, xy, tri)

    V_t, tempos, t_des, q_des, _, fusao_des = simular_termico(dominio, tags_face, f_joule)
    _, _, t_aco, q_aco, n_reav, fusao_aco = simular_termico(dominio, tags_face, f_joule, acoplado=True)
    _, _, t_aco_ref, _, n_reav_ref, fusao_ref = simular_termico(dominio, tags_face, f_joule, acoplado=True, tolerancia=0.0)
    em_c = lambda t: float(t) - 273.15
    marcos = [round(em_c(t_aco[int(round(t / passo_tempo))]), 1) for t in (1, 2, 5, 10, 20) if t <= tempo_final]
    print(f"desacoplado: T max final {em_c(t_des[-1]):.2f} C  fusao em: {fusao_des}")
    print(f"acoplado (tol {tolerancia_sigma:.0%}): T max final {em_c(t_aco[-1]):.2f} C  reavaliacoes: {n_reav}  fusao em: {fusao_aco}")
    print(f"acoplado (todo passo): T max final {em_c(t_aco_ref[-1]):.2f} C  reavaliacoes: {n_reav_ref}  fusao em: {fusao_ref}")
    print(f"diferenca acoplado tol x todo passo: {abs(t_aco[-1] - t_aco_ref[-1]):.3f} K  acoplado - desacoplado: {t_aco[-1] - t_des[-1]:.2f} K  fusao do estanho: {em_c(temperatura_fusao):.2f} C")
    print("acoplado, T max [C] em 1, 2, 5, 10, 20 s:", marcos)
    np.savetxt(f"{pasta_resultados}/temperatura.csv", np.c_[tempos, t_des, t_aco, t_aco_ref], delimiter=",", header="t_s,T_max_desacoplado_K,T_max_acoplado_K,T_max_acoplado_todo_passo_K", comments="")
    plotar_curva_temperatura({"desacoplado": (tempos, t_des), f"acoplado (tol {tolerancia_sigma:.0%})": (tempos, t_aco), "acoplado (todo passo)": (tempos, t_aco_ref)}, f"{pasta_resultados}/temperatura.png")
    xy_t, tri_t = V_t.tabulate_dof_coordinates()[:, :2], V_t.dofmap.list
    exportar_pos(f"{pasta_resultados}/temperatura.pos", {"T_desacoplado": q_des[:, tri_t] - 273.15, "T_acoplado": q_aco[:, tri_t] - 273.15}, xy_t, tri_t, tempos[::passo_saida])
