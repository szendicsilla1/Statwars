# Lineáris Regresszió (OLS) Diagnosztikai Ellenőrzőlista – StatWars Döntő

Ez az útmutató a klasszikus lineáris regresszió feltételeinek ellenőrzését és kezelését foglalja össze **optimális diagnosztikai sorrendben** (először a modell specifikációját és torzítatlanságát vizsgáljuk, utána a standard hibák pontosságát, végül a hibák eloszlását).

---

## Gyors áttekintés (1 perces diagnosztikai rutin)

| Sorrend | Feltétel | Fő R-parancs / Teszt | Ha sérül, mi a fő baj? | Elsődleges gyors megoldás |
| :--- | :--- | :--- | :--- | :--- |
| **1.** | **Linearitás** | `plot(m, which = 1)`, `resettest(m)` | Torzított $\beta$-becslések | `log()`, `I(x^2)`, interakció |
| **2.** | **Multikollinearitás hiánya** | `car::vif(m)`, `cor()` | Óriási standard hibák, rossz előjelek | Változó elhagyása, arányszám képzése |
| **3.** | **Homoszkedaszticitás** | `plot(m, which = 3)`, `bptest(m)` | Torzított $SE$ és $p$-értékek | `HC3` robusztus standard hiba |
| **4.** | **Hibatagok függetlensége** | `dwtest(m)`, `bgtest(m)` | Alulbecsült $SE$ (túl sok szign. változó) | Klaszterezett (`vcovCL`) vagy `NeweyWest` $SE$ |
| **5.** | **Exogenitás** | Szakmai / elméleti kontroll | Súlyosan torzított $\beta$-becslések | Kontrollváltozók, késleltetés, Fix hatás |
| **6.** | **Normalitás és kiugró pontok** | `plot(m, which = 2)`, `plot(m, which = 5)` | Kis mintán pontatlan próbák; egyenes elhúzása | CLT ($n > 100$), `log(y)`, winsorizálás |

---

## 1. Linearitás (Helyes funkcionális forma)

A modell feltételezi, hogy a függő változó ($Y$) várható értéke lineáris függvénye a magyarázó változóknak ($X_i$) és a paramétereknek ($\beta_i$).

* **Miért rossz, ha sérül?** Ha a valóságban a kapcsolat görbe (pl. exponenciális vagy U-alakú), az egyenes illesztése **torzított** $\beta$-becsléseket ad, és az előrejelzések is szisztematikusan tévedni fognak.
* **Hogyan vehető észre?**
  * **Vizuálisan:** Szórásdiagram ($X$–$Y$ térben), valamint a **Residuals vs. Fitted** ábra (`plot(modell, which = 1)`). Ha a piros simító görbe U-alakot, fordított U-t vagy hullámot mutat a 0-vonal körül, sérül a feltétel.
  * **Parciális reziduális diagram (`car::crPlots(modell)`):** Megmutatja, konkrétan melyik magyarázó változónál görbül a kapcsolat.
  * **Formális teszt:** **Ramsey RESET-teszt** ($H_0$: a funkcionális forma helyes; ha $p < 0{,}05$, specifikációs hiba van).
* **Mit tehetünk?**
  * **Logaritmizálás (`log(y)`, `log(x)`):** Gazdasági/pénzügyi adatoknál (pl. árbevétel, GDP, bér) az első számú megoldás; egyszerre kezelheti a nem-linearitást és a heteroszkedaszticitást.
  * **Polinomiális tag (`I(x^2)`):** Ha a kapcsolatnak van egy maximuma vagy minimuma (pl. életkor és jövedelem).
  * **Interakciós tag (`x1 * x2`):** Ha egy változó hatása eltér különböző alcsoportokban.
* **Kitekintés – Komplexebb modellek:**
  * **Spline regresszió / GAM (Generalized Additive Model):** A változók tartományát szakaszokra bontja, és sima, rugalmas görbéket illeszt rájuk anélkül, hogy előre meg kellene adni a pontos matematikai függvényformát.
  * **Fa-alapú modellek (Random Forest, XGBoost):** Döntési fák sokaságával automatikusan lekezelik a bonyolult nem-linearitásokat és a magasabb rendű interakciókat.

```r
library(lmtest)
library(car)

modell <- lm(y ~ x1 + x2, data = adatok)

# Vizuális ellenőrzés és RESET-teszt
plot(modell, which = 1)
crPlots(modell)
resettest(modell) # ha p < 0.05 -> nem-linearitás gyanúja
```

> **Mit mondjunk a versenyen?**
> *„Elsőként megvizsgáltuk a linearitás feltételének teljesülését szórásdiagramokkal, reziduum-ábrával és Ramsey RESET-teszttel. Ahol szisztematikus görbületet tapasztaltunk, ott logaritmikus transzformációval és négyzetes/interakciós tagokkal javítottuk a specifikációt. Amennyiben még rugalmasabb illesztésre lenne szükség, spline-alapú GAM vagy fa-alapú gépi tanulási modellek (pl. Random Forest) alkalmazása lenne a következő lépés.”*

---

## 2. Multikollinearitás hiánya

A magyarázó változók között nem lehet tökéletes lineáris kapcsolat, és gyakorlati szempontból túl erős korreláció sem.

* **Miért rossz, ha sérül?** A becsült $\beta$-együtthatók torzítatlanok maradnak, viszont a **standard hibájuk drasztikusan megnő**. Emiatt a változók egyenként nem tűnnek szignifikánsnak (magas $p$-értékek), miközben a modell együttes $R^2$-e és $F$-próbája magas, ráadásul **intuícióval ellentétes előjelek** is megjelenhetnek.
* **Hogyan vehető észre?**
  * **Korrelációs mátrix (`cor()`):** Páronkénti $|r| > 0{,}7\text{–}0{,}8$ már gyanús (de a 3 vagy több változó közötti együttmozgást nem látja).
  * **VIF – Variance Inflation Factor (`car::vif(modell)`):** Megmutatja, hányszorosára nő a becslés varianciája a többi változóval való korreláció miatt. **$\text{VIF} > 5$** figyelmeztető jel, **$\text{VIF} > 10$** súlyos probléma.
* **Mit tehetünk?**
  * **Redundáns változó elhagyása:** Két hasonló tartalmú mutató (pl. árbevétel és mérlegfőösszeg) közül a kevésbé fontos kivétele.
  * **Arányszám vagy egy főre jutó mutató képzése:** Gazdasági adatoknál a korrelációt gyakran a „méret” okozza. Ha elosztjuk a változókat egy méretmutatóval (pl. $\text{Adósság}/\text{Eszközök}$, GDP/fő), a multikollinearitás eltűnik.
* **Kitekintés – Komplexebb modellek:**
  * **Főkomponens-analízis (PCA):** Több egymással korreláló változót egymásra merőleges, korrelálatlan főkomponensekbe (indexekbe) sűrít össze.
  * **Ridge ($L_2$) és Lasso ($L_1$) regresszió:** Regularizált regressziók, amelyek büntetik a túl nagy együtthatókat. Egy minimális torzítás árán drasztikusan lecsökkentik a varianciát és stabilizálják a becslést (a Lasso a felesleges változók együtthatóját nullára is húzza).

```r
library(car)

# Páronkénti korreláció és VIF vizsgálata
cor(adatok[, c("x1", "x2", "x3")], use = "complete.obs")
vif(modell) # 5 felett figyelünk, 10 felett beavatkozunk
```

> **Mit mondjunk a versenyen?**
> *„A magyarázó változók közötti erős együttmozgást korrelációs mátrixszal és VIF-mutatókkal ellenőriztük, mivel a magas multikollinearitás felduzzasztja a standard hibákat és torzíthatja az előjeleket. Ahol magas VIF-értéket láttunk, ott a redundáns változók elhagyásával és arányszámok képzésével stabilizáltuk a modellt. Ha minden változó megtartása vagy a predikció maximalizálása lenne a cél, PCA-indexképzést vagy regularizált (Ridge/Lasso) regressziót alkalmaznánk.”*

---

## 3. Homoszkedaszticitás (Állandó hibaszórás)

A hibatagok varianciájának ($\text{Var}(\varepsilon_i | X) = \sigma^2$) állandónak kell lennie a magyarázó változók minden értéke mellett.

* **Miért rossz, ha sérül?** Heteroszkedaszticitás esetén az OLS-együtthatók továbbra is torzítatlanok maradnak, viszont a **standard hibák torzítottak lesznek**. Emiatt a $t$-próbák, $p$-értékek és konfidencia-intervallumok megbízhatatlanná válnak (hamis szignifikanciát eredményezhetnek).
* **Hogyan vehető észre?**
  * **Vizuálisan:** A **Residuals vs. Fitted** (`plot(modell, which = 1)`) ábrán a pontfelhő **tölcsérszerűen tágul**, vagy a **Scale-Location** (`plot(modell, which = 3)`) ábrán a piros vonal meredeken emelkedik.
  * **Formális teszt:** **Breusch–Pagan-teszt** (`lmtest::bptest(modell)`). $H_0$: homoszkedaszticitás; ha **$p < 0{,}05$**, heteroszkedaszticitás áll fenn.
* **Mit tehetünk?**
  * **HC3 robusztus standard hibák (első számú megoldás):** Nem változtatja meg az OLS $\beta$-együtthatóit, viszont korrigálja a standard hibákat és a $p$-értékeket, így a próbák újra érvényesek lesznek.
  * **Függő változó logaritmizálása (`log(y)`):** Pénzügyi és makroadatoknál összehúzza a skálát, és gyakran megszünteti a tölcsérszerű szóródást.
* **Kitekintés – Komplexebb modellek:**
  * **WLS (Weighted Least Squares) / GLS (Generalized Least Squares):** Ha a hibaszórás szerkezete ismert vagy modellezhető, ezek a módszerek kisebb súlyt adnak a nagy szórású megfigyeléseknek, így hatékonyabb (kisebb varianciájú) becslést adnak, mint az OLS.

```r
library(lmtest)
library(sandwich)

# 1. Tesztelés
plot(modell, which = 3)
bptest(modell) # ha p < 0.05 -> heteroszkedaszticitás

# 2. Javítás HC3 robusztus standard hibával
coeftest(modell, vcov = vcovHC(modell, type = "HC3"))
```

> **Mit mondjunk a versenyen?**
> *„Ellenőriztük a hibatagok állandó szórását reziduum-ábrával és Breusch–Pagan-teszttel. Mivel gazdasági adatoknál a heteroszkedaszticitás gyakori, és a hagyományos standard hibák megbízhatatlanná válhatnak, a hipotézisvizsgálatokhoz HC3 robusztus standard hibákat alkalmaztunk (amelyek a koefficienseket változatlanul hagyják, de korrigálják a $p$-értékeket). Ismert varianciaszerkezet esetén súlyozott legkisebb négyzetek (WLS) módszere is szóba jöhet.”*

---

## 4. Hibatagok függetlensége (Autokorreláció és klaszterezettség hiánya)

Az egyes megfigyelésekhez tartozó hibatagok nem korrelálhatnak egymással ($\text{Cov}(\varepsilon_i, \varepsilon_j | X) = 0$, ha $i \neq j$). Különösen **idősoros** és **paneladatoknál** sérül.

* **Miért rossz, ha sérül?** Pozitív autokorreláció vagy csoporton belüli összefüggés esetén a **standard hibák alulbecsültek lesznek**, így olyan változók is szignifikánsnak tűnnek, amelyek valójában nem azok. (Negatív autokorrelációnál pedig felülbecsültek lesznek a standard hibák.)
* **Hogyan vehető észre?**
  * **Adatszerkezetből:** Ha idődimenzió (évek, negyedévek) vagy ismételt megfigyelések (pl. ugyanazok a cégek/országok több éven át) szerepelnek az adatokban.
  * **Vizuálisan:** `acf(residuals(modell))` – ha az oszlopok kilógnak a kék szaggatott sávból.
  * **Formális tesztek:** **Durbin–Watson-teszt** (`dwtest()` – $0$ és $4$ között mozog; **$2$ = függetlenség**, $2$ alatt pozitív, $2$ felett negatív autokorreláció) és **Breusch–Godfrey-teszt** (`bgtest()` – magasabb rendű késleltetésekre is).
* **Mit tehetünk?**
  * **Kihagyott időbeli hatások pótlása:** Trendváltozó, év-dummyk (`factor(ev)`) vagy szezonalitás beépítése, illetve differenciázás ($\Delta Y_t$).
  * **Klaszterezett standard hibák (`vcovCL`):** Panel- vagy csoportos adatoknál korrigálja a csoporton belüli hibakorrelációt.
  * **Newey–West (HAC) standard hibák:** Idősoroknál egyszerre korrigál a heteroszkedaszticitásra és az autokorrelációra.
* **Kitekintés – Komplexebb modellek:**
  * **Fix hatású (Fixed Effects – `plm`) panelmodell:** Kiszűri az időben állandó, meg nem figyelt egyedi sajátosságokat (pl. ország- vagy vállalatspecifikus adottságokat).
  * **Dinamikus idősoros modellek (ARIMAX) / GLS (Prais–Winsten):** Kifejezetten modellezik a hibák vagy a függő változó időbeli átgyűrűzését.

```r
library(lmtest)
library(sandwich)

# Idősoros ellenőrzés (kétoldali DW-teszt és Breusch-Godfrey)
dwtest(modell, alternative = "two.sided")
bgtest(modell, order = 2)

# Javítás idősorra (Newey-West HAC) vagy panelre (klaszterezett SE)
coeftest(modell, vcov = NeweyWest(modell))
coeftest(modell, vcov = vcovCL(modell, cluster = ~ egyedi_id))
```

> **Mit mondjunk a versenyen?**
> *„A hibatagok függetlenségét az adatszerkezet alapján, valamint Durbin–Watson- és Breusch–Godfrey-tesztekkel vizsgáltuk. Mivel a pozitív autokorreláció alulbecsüli a standard hibákat, időbeli hatások (év-dummyk/trend) beépítésével, valamint klaszterezett (paneladatoknál) vagy Newey–West robusztus standard hibákkal korrigáltuk a becslést. Mélyebb elemzéshez fix hatású panelmodellt vagy dinamikus ARIMAX-megközelítést használnánk.”*

---

## 5. Exogenitás (Endogenitás hiánya)

A magyarázó változók nem korrelálhatnak a hibataggal ($\text{Cov}(X_i, \varepsilon_i) = 0$). Akkor sérül, ha **kihagytunk egy fontos változót**, **fordított okság** áll fenn ($Y$ is hat $X$-re), vagy súlyos **mérési hiba** van $X$-ben.

* **Miért rossz, ha sérül?** Ez a legsúlyosabb hiba: **torzított és inkonzisztens $\beta$-becsléseket** eredményez (gyakran ez okozza az intuícióval ellentétes előjeleket), és ezen a mintanagyság növelése sem segít.
* **Hogyan vehető észre?**
  * **Nincs rá univerzális statisztikai teszt** – elsősorban **közgazdasági/szakmai logikával** és oksági gondolkodással szűrhető ki (pl. „Van-e olyan nem mért tényező, ami egyszerre hat $X$-re és $Y$-ra?”). Ha van megfelelő instrumentumunk, a **Wu–Hausman-teszt** alkalmazható.
* **Mit tehetünk?**
  * **Releváns kontrollváltozók bevonása:** A torzító tényezők explicit szerepeltetése a modellben.
  * **Késleltetett magyarázó változó (`lag(x)`):** A fordított okság mérséklésére (a múltbeli $X_{t-1}$ hat a jelenlegi $Y_t$-re).
* **Kitekintés – Komplexebb modellek:**
  * **Instrumentális változós becslés (IV / 2SLS – kétlépcsős legkisebb négyzetek):** Olyan külső változót ($Z$) keres, amely korrelál a problémás $X$-szel, de csak azon keresztül hat $Y$-ra, így kiszűri az endogenitásból fakadó torzítást.
  * **Fix hatású (Fixed Effects) modellek:** Kiszűrik az összes időben állandó, meg nem figyelt kihagyott változót.

> **Mit mondjunk a versenyen?**
> *„Az exogenitás teljesülését szakmai-oksági szempontból mérlegeltük, mivel a kihagyott változók vagy a fordított okság torzítja a paraméterbecsléseket. Ezt releváns kontrollváltozók bevonásával (és szükség esetén késleltetett változókkal) mérsékeltük. További kutatásban instrumentális változós (2SLS) becsléssel vagy fix hatású panelmodellel lehetne még tisztábban azonosítani az oksági hatást.”*

---

## 6. Hibatagok normalitása (és kiugró értékek kezelése)

A hibatagok normális eloszlást követnek: $\varepsilon_i \sim \mathcal{N}(0, \sigma^2)$.

* **Miért rossz, ha sérül?** Ez az egyetlen feltétel, amely **nem szükséges** az OLS torzítatlanságához. **Kis mintán** ($n < 30\text{–}50$) pontatlanná teszi a $t$- és $F$-próbákat. **Nagy mintán** a centrális határeloszlás-tétel (CLT) miatt a becslések eloszlása így is normális lesz – kivéve, ha a sérülést néhány **extrém befolyásoló pont** okozza, amelyek fizikailag elhúzzák a regressziós egyenest.
* **Hogyan vehető észre?**
  * **Vizuálisan:** **Normal Q–Q ábra** (`plot(modell, which = 2)` – a pontoknak a 45 fokos egyenesre kell illeszkedniük) és **Residuals vs. Leverage** (`plot(modell, which = 5)` – van-e a Cook-távolságon kívül eső pont).
  * **Formális teszt és mutató:** **Shapiro–Wilk-teszt** (`shapiro.test(residuals(modell))`, $H_0$: normalitás) és **Cook-távolság** (`cooks.distance(modell)` – $4/n$ felett gyanús, $1$ felett súlyosan torzít).
* **Mit tehetünk?**
  * **Nagy mintán ($n > 100$):** Ha nincsenek extrém Cook-távolságú pontok, hivatkozzunk a centrális határeloszlás-tételre.
  * **Logaritmizálás (`log(y)`):** Megszünteti a jobbra ferdeséget.
  * **Érzékenységvizsgálat / Winsorizálás:** Extrém kiugró pontoknál futtassuk le a modellt velük és nélkülük is (vagy vágjuk vissza a szélső 1–2%-ot), és mutassuk be mindkét eredményt.
* **Kitekintés – Komplexebb modellek:**
  * **Robusztus regresszió (`MASS::rlm()`):** M-becsléssel automatikusan kisebb súlyt ad a kiugró megfigyeléseknek, így egyetlen extrém érték sem rántja el az egyenest.
  * **Kvantilis / medián regresszió (`quantreg::rq(..., tau = 0.5)`):** Az átlag helyett a feltételes mediánt becsüli, így érzéketlen a szélsőértékekre és eloszlási feltevésekre.

```r
# Normalitás és befolyásoló pontok ellenőrzése
plot(modell, which = 2) # Q-Q plot
plot(modell, which = 5) # Residuals vs Leverage (Cook-távolság)
shapiro.test(residuals(modell))

# Legnagyobb hatású megfigyelés megkeresése
which.max(cooks.distance(modell))
```

> **Mit mondjunk a versenyen?**
> *„Végül Q–Q diagrammal, Shapiro–Wilk-teszttel és Cook-távolsággal ellenőriztük a hibatagok normalitását és az extrém befolyásoló pontokat. A megfelelő mintanagyság miatt a centrális határeloszlás-tétel biztosítja a becslések aszimptotikus normalitását, az extrém megfigyelések hatását pedig érzékenységvizsgálattal kontrolláltuk (szükség esetén robusztus vagy kvantilis regresszió alkalmazható).”*

---

## Bónusz: Modell teljesítménye és összehasonlítása (7. lépés a listádról)

Miután a feltételeket ellenőriztük és javítottuk, a modell jóságát az alábbiakkal értékeljük:
* **Magyarázóerő (in-sample):** $R^2$ és **Korrigált $R^2$ (`Adjusted R-squared`)** – utóbbi bünteti a feleslegesen bevont változókat, ezért több modell összehasonlításához mindig ezt használd.
* **Előrejelzési pontosság (out-of-sample):** **RMSE** (négyzetes középhiba – jobban bünteti a nagy tévedéseket) és **MAE** (abszolút középhiba), ideális esetben **keresztvalidációval (k-fold cross-validation)** vagy tanuló/teszt felosztással számolva.