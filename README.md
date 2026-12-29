# Chem: laboratório virtual de química

Simulador de recipientes com água, gases, sólidos e metais, isolados ou ligados por tubos. Não existe tabela "A + B → C": o
resultado sai de uma única tabela de dados (ΔfH°, ΔfG°, Cp), de cinco famílias cinéticas (troca gás–líquido,
abertura, dissolução, eletrodo e passivação) e dos balanços de massa, carga e energia.

Cobre as cinco fases do plano: dados, núcleo de um recipiente, rede de vidrarias, falhas mecânicas (rolha
que salta, vidro que quebra, líquido que transborda) e a bancada na tela.

É um jogo. As pressões e temperaturas de ruptura são estimativas: não servem para decidir o que é seguro
num laboratório de verdade.

## Abrir a bancada

Abra `web/dist/chem.html` no navegador. É um arquivo só, funciona sem internet e sem servidor, e pode ser
copiado para outro computador ou tablet. Para gerá-lo de novo depois de mexer no código (o alvo
`wasm32-unknown-unknown` do Rust precisa estar instalado):

```powershell
powershell -ExecutionPolicy Bypass -File web\build.ps1
```

Toque num recipiente para ver instrumentos e controles; arraste para mudar de lugar ou pôr num suporte.
Espaço pausa, e a tecla F mostra os quadros por segundo. A tela não calcula química: manda comandos de texto
ao simulador, que roda numa Web Worker, e desenha os retratos que ele devolve (os comandos estão em
`crates/lab/src/lib.rs`).

## Testar

```powershell
cargo test --workspace
```

Além das misturas, `tests/comandos.rs` simula o uso pela interface: mexer no frasco no meio da
simulação, avançar quadro a quadro e mandar valores inválidos (`SEQ_N` define quantas sequências).

Fuzz completo (10 mil misturas, cerca de 30 s):

```powershell
$env:FUZZ_N = 10000; cargo test -p kernel --test fuzz -- --nocapture
```

`FUZZ_FROM` escolhe a primeira semente; `FUZZ_SEED` repete uma só, imprimindo cada passo.

Fuzz da rede (montagens aleatórias de 2 a 4 recipientes, mexidas no meio; 1.500 levam cerca de 40 s em
release):

```powershell
$env:REDE_N = 1500; cargo test --release -p kernel --test fuzz_rede -- --nocapture
```

`REDE_FROM` e `REDE_SEED` funcionam como os de cima.

## Usar

```rust
let mut c = Container::new(Arc::new(Database::new()), Vessel::erlenmeyer_250(),
                           Ambient::default(), Closure::Open);
c.add_solution(0.1, &[("Cu2+", 0.1), ("Cl-", 0.2)], 298.15)?; // kg de água, mol/kg, K
c.add_solid("Zn", 0.03, 1e-3, 298.15)?;                       // mol, diâmetro em m, K
c.advance(600.0)?;                                            // s
println!("{:?} Cu depositado: {} mol", c.snapshot(), c.moles("Cu"));
```

Vários recipientes ligados. Este apaga o bico com o tubo ainda mergulhado na água fria:

```rust
let db = Arc::new(Database::new());
let novo = |v, tampa| Container::new(db.clone(), v, Ambient::default(), tampa);
let mut balao = novo(Vessel::round_flask_250(), Closure::Closed);
balao.add_solution(0.08, &[], 298.15)?;
let mut bequer = novo(Vessel::beaker_250(), Closure::Open);
bequer.add_solution(0.2, &[], 283.15)?;

let mut rede = Network::new();
let (balao, bequer) = (rede.add(balao, 0.0), rede.add(bequer, 0.0)); // recipiente, altura do fundo em m
rede.connect(Tube::new(balao, bequer, 6e-3, 0.4).dip_to(0.01))?;     // diâmetro e comprimento em m
rede.node_mut(balao).set_heater(250.0);                              // W
rede.advance(400.0)?;
rede.node_mut(balao).set_heater(0.0);
rede.advance(120.0)?;
println!("{:?}", rede.events()); // SuckBack: a água do béquer foi sugada para o balão
```

Ninguém informa o que um tubo carrega. Borbulhamento, sifão e sucção reversa saem das pressões, dos
níveis e de a ponta estar mergulhada ou não. Com `.check_valve()` no tubo, a sucção não acontece.
`Container::condenser` e `rede.reflux(...)` montam um refluxo.

Falhas também não são roteirizadas: saem da pressão, do calor na parede e do volume. Quebrar não devolve
erro. O conteúdo cai na bancada, o tempo segue e a falha fica registrada:

```rust
let mut c = Container::new(Arc::new(Database::new()), Vessel::erlenmeyer_250(),
                           Ambient::default(), Closure::Open);
c.set_flaw(7);                                                // sorteia a resistência desta peça
c.add_solution(0.1, &[("H+", 0.5), ("Cl-", 0.5)], 298.15)?;
c.settle()?;
c.set_closure(Closure::Closed);                               // tampa travada; Closure::STOPPER é a rolha
c.add_solid("NaHCO3", 0.05, 200e-6, 298.15)?;
c.advance(60.0)?;
println!("{:?} quebrado: {}", c.incidents(), c.is_broken());
```

`Vessel::beaker_250().made_of(Glass::SODA_LIME)` troca o vidro e `.unbreakable()` desliga a quebra. Sem
`set_flaw`, a peça tem a resistência mediana. Na rede, `rede.seed` sorteia todas (a mesma semente repete a
mesma simulação) e `rede.incidents()` diz qual recipiente falhou. Os tubos ligados a um recipiente quebrado
se soltam, e depois disso ele devolve `Broken` a quem tentar enchê-lo.

Durante a simulação, `rede.pour(de, para, m3)` verte, `rede.set_elevation(id, m)` muda a altura,
`rede.prime(tubo)` enche um sifão e `rede.remove(id)` retira o recipiente. Um recipiente vazio não impede os
outros de seguir: `rede.fault(id)` diz por que ele está parado.

## Organização

| Crate | Papel |
|---|---|
| `chem` | Espécies, termodinâmica, atividade (Davies), álgebra das reações |
| `solver` | LU com equilíbrio de linhas, controle de passo |
| `kernel` | Recipiente: taxas, passo implícito acoplado, ledger inteiro. `flow` resolve os recipientes ligados num só sistema; `network` é a API da rede; `mechanics` tem as tensões e a resistência do vidro |
| `lab` | Ponte com a tela: catálogo de reagentes, comandos em texto, retrato em JSON, cores e WebAssembly |

`web/` tem a tela em JavaScript puro: `engine.js` (tempo e simulador), `scene.js` (desenho), `app.js` (painéis e
gestos) e `build.ps1`, que junta tudo.

As quantidades são inteiros `i128` com quantum de 1e-21 mol. Átomos e carga se conservam por igualdade
exata, não por tolerância.

## O que foi verificado

| Teste | Resultado |
|---|---|
| Dados contra tabelas publicadas | 43 reações a 25 °C, 7 constantes entre 5 e 90 °C (desvio ≤ 0,07 em log K), calores de dissolução e valores de formação |
| 1. pH contra padrões | desvio ≤ 0,03 (HCl, acetato, carbonato, HOAc, NH₃, Ca(OH)₂ saturado) |
| 1. Tampão | 0 passos rejeitados em 27 |
| 2. Titulação HOAc × NaOH | desvio máximo 0,002 pH contra oráculo independente |
| 3. Zn + CuCl₂ / Cu + HCl | deposita todo o Cu / 3e-10 mol de H₂ em 1 h |
| 4. 1% de Cu na área do Zn | corrosão 13,5× mais rápida |
| 5. Al | inerte em água; em HCl a taxa quadruplica após indução; 122 A/m² em NaOH 1 M |
| 6. CaCO₃, 1 mm contra 5 mm | taxa inicial 4,97× maior (ideal 5) |
| 7. NaHCO₃ + HCl, Erlenmeyer | aberto: nada acontece; rolha: salta a 0,30 bar; travado: rompe a 0,89 bar, 17 s depois. O balão redondo travado aguenta 4,2 bar |
| 8. Ebulição | 101,1 °C a 1 atm; 83,9 °C a 0,5 atm (tabelado: 100,0 e 81,3) |
| 9. Refluxo fervendo 15 min | com água no condensador perde 0,001 mol de 5,55; sem água, 2,50 mol (45%); com 0,2 g/s de água, 1,35 mol |
| 10. Apagar o bico com o tubo na água | sucção 37 s depois; parede 25 K mais quente que a água, tensão estimada de 2,4 MPa contra 30 MPa de resistência: o vidro aguenta. Com válvula de retenção não há sucção e o balão fica a 0,26 bar |
| Sifão | segue Bernoulli com perda de carga: partindo de 53 mm de desnível, desvio de 0,7 mm depois de 60 s |
| Vácuo por condensação | o Erlenmeyer implode a 0,89 bar abaixo do ar; o balão redondo aguenta |
| Vidro a 150 °C recebe água a 20 °C | soda-cal quebra, borossilicato não |
| 11. Fuzz | conservação exata, nada negativo, entropia nunca cai em sistema isolado; 10.000 misturas (cerca de 1.500 quebras) e 2.000 redes (663 quebras) sem falha |
| Tela, 6 recipientes a 10× | 60 quadros/s em 955 quadros, pior de 17,1 ms, a 10× reais (1280×800, Intel Iris Xe); a simulação ocupa 13% de um núcleo |

## Limites conhecidos

**Dados.** A tabela foi conferida contra CODATA, as bases WATEQ4F e MINTEQ do USGS, SUPCRT, NIST e OpenStax
(`crates/chem/tests/publicados.rs`). Ficaram sem fonte as entalpias de alguns complexos de cobre e zinco, o
Cp de três metais e de vários sólidos e os volumes molares. Em CuCl₂, CuO, Cu(NH₃)₄²⁺ e Al³⁺ as próprias
fontes discordam. A lista completa está no começo de `crates/chem/src/data.rs`.

**Cinética.** O *sentido* das reações vem da termodinâmica. A *velocidade* depende de parâmetros
que são em boa parte estimativas, marcados com `Confidence` e reunidos em `rates::tuning`.

**Soluções concentradas.** Davies vale até cerca de 0,5 mol/kg; acima disso
`activity_model_valid()` devolve `false` e o pH é aproximado. Em salmoura extrema o kernel para com
`TooConcentrated`, porque o Cp dos íons em diluição infinita tornaria a capacidade térmica negativa.
Resolver isso pede Pitzer ou eNRTL com Cp de excesso.

**Exige água líquida.** Frasco seco, ou que secou fervendo, devolve `NoWater`.

**Precisão no tempo.** O integrador é de 1ª ordem. Avançar 60 s de uma vez ou em quadros de 1/60 s muda
o cobre depositado sobre zinco em cerca de 9%, o pior caso conhecido. `set_max_step` reduz isso.

**Rede.** Os tubos não trocam calor nem guardam volume, e sólidos não passam por eles. A densidade é a
da água para qualquer solução, e a energia potencial é ignorada. Todo recipiente ligado precisa conter
água líquida: não dá para destilar para um frasco seco. Encher demais um recipiente tampado
devolve `Overfilled`; o aberto transborda.

**Tela.** As cores das soluções e dos sólidos são aproximações visuais, e os indicadores só pintam: não
entram no balanço de ácido e base. Bolhas, vapor e grãos ilustram as vazões e massas simuladas, sem valor de
medida. Recipientes não se salvam: fechar a página perde a bancada.

**Falhas.** A resistência do vidro (mediana de 30 MPa, dispersão de Weibull), a troca de calor no choque
térmico e a área aquecida pela chama são estimativas. O vidro está inteiro ou quebrado: não há trinca
parcial nem fadiga. Estilhaços não atingem os vizinhos, a poça na bancada não reage, e a água superaquecida
de um frasco que rompe não vira vapor de repente. A ponta de um tubo que se soltou conta como aberta ao ar,
mesmo se estava mergulhada. Corrosão da parede não existe: faltam o flúor e o HF na tabela, e a soda quente
levaria semanas. Também não há alerta de reação fora de controle.

**Não implementado.** Decomposição térmica de sólidos, combustão, nitrato, Cl₂ e grafite. A
hidratação do CO₂ é tratada como instantânea.

**Superaquecimento.** A água ferve de 1 a 3 K acima do ponto tabelado, e o excesso cresce conforme o
volume cai. É efeito da área de bolhas adotada, não medida.
