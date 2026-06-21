#------------------------------------------------------------------
# Kuidas leida tasakaal riski ja tootluse vahel?
# Portfelli optimeerimise Shiny rakendus
#------------------------------------------------------------------

# Laeme vajalikud paketid mällu
library(shiny)      # Veebirakenduse raamistik
library(jsonlite)   # Yahoo Finance otsingu vastuste parsimiseks
library(tidyquant)  # Finantsandmete (Yahoo Finance) allalaadimiseks ja analüüsiks
library(tidyverse)  # Andmetöötluse tööriistad (dplyr, tidyr jne)
library(plotly)     # Interaktiivsete jooniste tegemiseks
library(quadprog)   # Ruutplaneerimise matemaatikaks (minimeerimisülesanded)

#---------------------------------------------------------------------
# Abifunktsioonid matemaatika ja andmetöötluse jaoks
#---------------------------------------------------------------------------

# Laeme Yahoo Finance'ist aktsiate hinnad etteantud ajaperioodi kohta
lae_andmed <- function(symbolid, algus, lopp) {
  tq_get(symbolid, from = algus, to = lopp, get = "stock.prices")
}

# Arvutame aktsiate igakuised protsentuaalsed tootlused
arvuta_tootlused <- function(andmed) {
  andmed %>%
    group_by(symbol) %>% 
    tq_transmute(select = adjusted,                  
                 mutate_fun = periodReturn,          
                 period = "monthly",                 
                 col_rename = "tootlus") %>%         
    ungroup() 
}

# Muudame pikas formaadis tootluste andmestiku laiaks maatriksiks (ilma kuupäevadeta),
# seda on vaja matemaatiliste maatriksarvutuste tegemiseks.
tootlused_maatriksiks <- function(tootlused_pikk) {
  tootlused_pikk %>%
    pivot_wider(names_from = symbol, values_from = tootlus) %>% 
    arrange(date) %>%   
    select(-date) %>%       
    drop_na() %>%       
    as.matrix()         
}

# Muudame tootluste andmestiku laiaks tabeliks, kuid jätame kuupäevad alles.
# Seda on vaja hiljem ajalooliseks järeltestimiseks (backtesting).
tootlused_maatriksiks_kuupaevadega <- function(tootlused_pikk) {
  tootlused_pikk %>%
    pivot_wider(names_from = symbol, values_from = tootlus) %>%
    arrange(date) %>%
    drop_na()
}

# Arvutame portfelli oodatava kogutootluse aktsiate kaalude ja keskmiste tootluste põhjal.
portfelli_tootlus <- function(kaalud, oodatavad) {
  sum(kaalud * oodatavad)
}

# Arvutab portfelli riski (standardhälbe) kasutades kovariatsioonimaatriksit.
portfelli_risk <- function(kaalud, kov_maatriks) {
  sqrt(as.numeric(t(kaalud) %*%
                    kov_maatriks %*%
                    kaalud))
}

# Arvutame portfelli Sharpe'i suhtarvu (tootluse ja riski suhe), võttes arvesse riskivaba tulumäära.
portfelli_sharpe <- function(kaalud, oodatavad, kov_maatriks, rf_kuu = 0.03/12) { 
  tootlus <- portfelli_tootlus(kaalud, oodatavad)
  risk    <- portfelli_risk(kaalud, kov_maatriks)
  
  # Aastane tootlus ja risk
  aastane_tootlus <- (1 + tootlus)^12 - 1
  aastane_risk <- risk * sqrt(12)
  aastane_rf <- (1 + rf_kuu)^12 - 1
  
  (aastane_tootlus - aastane_rf) / aastane_risk
}

# Leiame efektiivsuse piirjoone(kõvera) (parimad risk-tootlus punktid) simuleeritud portfellide andmetest.
efektiivuse_kõver <- function(sim) {
  sim %>%
    arrange(risk) %>%
    mutate(max_tootlus = cummax(tootlus)) %>%
    filter(tootlus == max_tootlus) %>%
    distinct(risk, .keep_all = TRUE) %>%   # väldib duplikaate samal riskitasemel
    select(risk, tootlus, sharpe) %>%
    arrange(risk)
}

# Genereerime etteantud arvu (n_sim) juhuslikke portfelle (Monte Carlo simulatsioon).
# Arvutame iga juhusliku kaalude jaotuse kohta portfelli tootluse, riski ja Sharpe'i suhtarvu.
monte_carlo <- function(oodatavad, kov_maatriks, n_sim = 10000, luhi_muuk = FALSE, rf_kuu = 0.03/12) {
  n <- length(oodatavad) 
  results <- matrix(NA, nrow = n_sim, ncol = n + 3) 
  
  for (i in seq_len(n_sim)) {
    kaalud_raw <- runif(n, min = if (luhi_muuk) -0.5 else 0, max = 1)
    if (sum(kaalud_raw) <= 0) kaalud_raw <- kaalud_raw + abs(sum(kaalud_raw)) + 0.1
    kaalud <- kaalud_raw / sum(kaalud_raw)
    
    r  <- portfelli_tootlus(kaalud, oodatavad)
    s  <- portfelli_risk(kaalud, kov_maatriks)
    sh <- portfelli_sharpe(kaalud, oodatavad, kov_maatriks, rf_kuu)
    
    results[i, ] <- c(kaalud, r, s, sh)
  }
  
  col_nimed <- c(names(oodatavad), "tootlus", "risk", "sharpe")
  as.data.frame(results, stringsAsFactors = FALSE) %>%
    setNames(col_nimed)
}

#-----------------------------------------------
# KÕIGE OLULISEM FUNKTSIOON(optimeeri_portfell)
#----------------------------------------------------

# Leiame täpsed osakaalud (kaalud), kui palju igasse aktsiasse investeerida, et saavutada 
# eesmärk (kas minimeerida riski või maksimeerida Sharpe'i suhtarvu).
optimeeri_portfell <- function(oodatavad, kov_maatriks,      
                               eesmärk = "min_risk",         
                               luhi_muuk = FALSE,             
                               sihtootlus = NULL,             
                               rf_kuu = 0.03/12) {            
  
  # Leiame, mitu aktsiat meil portfellis on (n).
  n <- length(oodatavad)                                      
  
  # Kõikide aktsiate kaalude summa peab kokku andma 100% ehk 1.0 
  Aeq <- matrix(rep(1, n), nrow = 1)  # Loome ühtedest koosneva rea-maatriksi, et nõuda kaalude summat 1
  beq <- 1                            # Kaalude summa on 1
  
  # Min risk
  if (eesmärk == "min_risk") {                                
    Dmat <- 2 * kov_maatriks    # quadprog pakett nõuab kovariatsioonimaatriksi korrutamist 2-ga
    dvec <- rep(0, n)     # Lineaarne osa puudub riski minimeerimisel (seetõttu kõik nullid)
    
    if (!is.null(sihtootlus)) {                             
      Amat <- cbind(t(Aeq), oodatavad) # Lisame piirangute hulka nii kaalude summa nõude kui ka tootluse nõude
      bvec <- c(beq, sihtootlus)      # Väärtused, millega Amat tulbad peavad võrduma (1 ja sihttootlus)
      meq  <- 2L                    
    } else {                            
      Amat <- t(Aeq)  # Piiranguks jääb ainult see, et kaalude summa on 1
      bvec <- beq                                             
      meq  <- 1L                                              
    }
    
    alumine_piir <- if (luhi_muuk) -0.5 else 0  # Kui lühimüük on lubatud, võib kaal olla kuni -50%, muidu peab olema vähemalt 0%
    
    Amat <- cbind(Amat, diag(n))   # Lisame maatriksisse iga aktsia individuaalse piirangu
    bvec <- c(bvec, rep(alumine_piir, n)) # Seame igale aktsiale eelnevalt leitud alumise piiri väärtuse
    
    tryCatch({                                          
      sol <- solve.QP(Dmat, dvec, Amat, bvec, meq = meq)  # Lahendame ruutplaneerimisülesande optimaalsete kaalude leidmiseks
      list(kaalud = sol$solution, viga = FALSE) 
    }, error = function(e) {      # Kui lahendamine ebaõnnestub (nt matemaatiline vastuolu piirangutes)
      list(kaalud = rep(1/n, n), viga = TRUE)   # Tagastame ohutu varuvariandina võrdselt jaotatud kaalud ja veateate
    })
    
  } else {    # Kui eesmärk on Max Sharpe
    neg_sharpe <- function(w) {   # Abifunktsioon Sharpe'i arvutamiseks (optim otsib miinimumi, seega teeme negatiivseks)
      summa <- sum(w)                                       
      if (summa <= 0) return(1e6) # Kui summa on null või negatiivne, siis one ebasobiv portfell
      
      w_norm <- w / summa # Normaliseerime kaalud, et need annaksid kokku täpselt 1
      
      alumine_piir <- if (luhi_muuk) -0.5 else 0 # Leiame alampiiri vastavalt lühimüügi sättele
      
      if (any(w_norm < alumine_piir)) return(1e6)   # Kui mõni kaal murrab alampiiri, siis one ebasobiv portfell
      if (any(w_norm > 1.5)) return(1e6)    # Kui mõni aktsia moodustab üle 150%, siis one ebasobiv portfell
      
      -portfelli_sharpe(w_norm, oodatavad, kov_maatriks, rf_kuu) # Tagastame negatiivse Sharpe'i suhtarvu 
    }
    
    w0 <- rep(1/n, n)                                         # Loome alguspunktiks võrdsete kaaludega (1/n) portfelli
    piirid_madal <- if (luhi_muuk) rep(-0.5, n) else rep(0, n)
    piirid_kõrge <- rep(1.5, n)                               
    
    parima_sharpe <- -Inf  # Algne parim Sharpe'i skoor on miinus lõpmatus
    parimad_kaalud <- w0 # Algselt loeme parimaks võrdsete kaaludega jaotust
    
    set.seed(42)                                             
    
    for (trial in 1:50) {  # Teeme 50 erinevat optimeerimise katset erinevatest alguspunktidest
      w_alg <- runif(n, 0, 1) # Genereerime juhuslikud algkaalud vahemikus 0 kuni 1
      w_alg <- w_alg / sum(w_alg)  # Normaliseerime juhuslikud kaalud, et summa oleks 1
      
      res <- tryCatch(     # Proovime leida parima lahenduse käesolevast alguspunktist
        optim(w_alg, neg_sharpe, method = "L-BFGS-B", # Kasutame piiranguid lubavat L-BFGS-B optimeerimisalgoritmi
              lower = piirid_madal, upper = piirid_kõrge,     
              control = list(maxit = 500)), # Piirame otsingu maksimaalselt 500 sammuga iteratsiooni kohta
        error = function(e) NULL                              
      )
      
      if (!is.null(res)) {   
        w_norm <- res$par / sum(res$par) # Teeme saadud kaalude summa kindluse mõttes uuesti täpselt 1-ks
        sh <- portfelli_sharpe(w_norm, oodatavad, kov_maatriks, rf_kuu) # Arvutame nende kaalude tegeliku Sharpe'i suhtarvu
        
        if (sh > parima_sharpe) {                             
          parima_sharpe <- sh # uus parim Sharpe
          parimad_kaalud <- w_norm  # Jätame selle katse kaalud meelde kui uued parimad
        }
      }
    }
    list(kaalud = parimad_kaalud, viga = FALSE)   
  }
}

# Arvutab portfelli ajaloolise käitumise (kumulatiivse väärtuse) etteantud kaalude ja ajalooliste andmete põhjal.
tagasitesti_portfell <- function(kaalud, tootlused_df) {
  kuupäevad <- tootlused_df$date
  m         <- as.matrix(tootlused_df %>% select(-date))
  kuu_tootlus <- as.numeric(m %*% kaalud)
  kumulatiiv  <- cumprod(1 + kuu_tootlus)
  
  data.frame(
    date        = kuupäevad,
    kumulatiiv  = kumulatiiv,
    kuu_tootlus = kuu_tootlus
  )
}

# Arvutab portfelli järeltestimise peamised statistikud (aastane tootlus, risk, Sharpe jne).
tagasitesti_statistikud <- function(bt_df, rf_kuu = 0.03/12) {
  r   <- bt_df$kuu_tootlus
  ann_tootlus <- (tail(bt_df$kumulatiiv, 1))^(12 / nrow(bt_df)) - 1
  ann_risk    <- sd(r) * sqrt(12)
  ann_rf      <- (1 + rf_kuu)^12 - 1
  sharpe      <- (ann_tootlus - ann_rf) / ann_risk
  kum         <- bt_df$kumulatiiv
  kogu_kasv   <- tail(kum, 1) - 1
  
  list(ann_tootlus = ann_tootlus, ann_risk = ann_risk, sharpe = sharpe, kogu_kasv = kogu_kasv)
}

# --------------------------------------------------------------------------
# UI (Kasutajaliides)
# ----------------------------------------------------------------------------------------

ui <- fluidPage(
  # CSS kujundus, et muuta äpp visuaalselt puhtamaks
  tags$head(
    tags$style(HTML("
      body { font-family: 'Segoe UI', sans-serif; background: #f8f9fa; }
      .well { background: #ffffff; border: 1px solid #dee2e6; border-radius: 8px; }
      h2 { color: #2c3e50; font-weight: 700; }
      h4 { color: #34495e; }
      .nav-tabs > li.active > a { background-color: #2980b9; color: white; border-color: #2980b9; }
      .btn-primary { background-color: #2980b9; border-color: #2471a3; }
      .info-box { background: #eaf4fb; border-left: 4px solid #2980b9;
                  padding: 12px 16px; border-radius: 4px; margin-bottom: 12px; }
      .warning-box { background: #fef9e7; border-left: 4px solid #f39c12;
                     padding: 12px 16px; border-radius: 4px; margin-bottom: 12px; }
      .stat-box { background: #ffffff; border: 1px solid #dee2e6; border-radius: 8px;
                  padding: 14px; margin-bottom: 12px; text-align: center; }
    ")),
    tags$script(HTML("
      Shiny.addCustomMessageHandler('yf_results', function(opts) {
        window._yf_results = opts;
        var sel = $('#symbolid')[0].selectize;
        if (sel) {
          opts.forEach(function(o) { sel.addOption(o); });
          sel.refreshOptions(true);
        }
      });
    "))
  ),
  
  # Äpi pealkiri
  titlePanel(
    div(
      h2("Nutika Investori äpp"),
      h4("Kuidas leida tasakaal riski ja tootluse vahel?", style = "color:#7f8c8d; font-weight:400;")
    )
  ),
  
  # Peamine lehe struktuur (vasakul paneelil sisendid, paremal sisu)
  sidebarLayout(
    sidebarPanel(
      width = 3,
      
      # Aktsiate otsing ja valik
      strong("Otsi aktsiat:"),
      div(style = "display:flex; gap:4px; margin-top:4px; margin-bottom:8px;",
        textInput("otsing_tekst", label = NULL,
                  placeholder = "Ticker või nimi (nt TSLA, Apple)..."),
        actionButton("otsing_nupp", "Otsi",
                     style = "height:34px; padding:0 10px; margin-top:0;")
      ),
      uiOutput("otsingu_tulemused_ui"),
      br(),
      strong("Valitud portfelli aktsiad:"),
      selectizeInput(
        inputId = "symbolid",
        label   = NULL,
        choices  = c("AAPL"="AAPL","MSFT"="MSFT","GOOGL"="GOOGL","AMZN"="AMZN","META"="META"),
        selected = c("AAPL","MSFT","GOOGL","AMZN","META"),
        multiple = TRUE,
        options  = list(placeholder = "Aktsiad ilmuvad siia...")
      ),
      
      hr(),
      
      # Ajaperioodi valik
      dateRangeInput("periood",
                     "Ajaperiood:",
                     start = Sys.Date() - 5*365,
                     end   = Sys.Date() - 30,
                     format = "yyyy-mm-dd",
                     language = "et"),
      
      hr(),
      
      # Lühikeseks müügi valik
      checkboxInput("luhi_muuk",
                    "Luba lühikeseks müük",
                    value = FALSE),
      
      # Simulatsioonide arvu valik
      sliderInput("n_sim",
                  "Monte Carlo simulatsioonide arv:",
                  min = 500, max = 5000, value = 1000, step = 500),
      
      # Optimeerimise eesmärgi valik
      radioButtons("eesmärk",
                   "Optimeerimise eesmärk:",
                   choices = c("Minimeeri risk"     = "min_risk",
                               "Maksimeeri Sharpe" = "max_sharpe"),
                   selected = "max_sharpe"),
      
      hr(),
      
      # Arvutamise nupp
      actionButton("arvuta", "Arvuta portfell",
                   class = "btn-primary btn-block",
                   style = "font-size:16px; padding:10px;"),
      
      br(),
      uiOutput("viga_ui") # Ruum veateadete näitamiseks
    ),
    
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "vahelehed",
        
        # Vaheleht 1: Efektiivsuse kõver
        tabPanel("Efektiivsuse kõver",
                 br(),
                 div(class = "info-box",
                     strong("Mida see graafik näitab?"),
                     " Iga punkt on üks võimalik portfell, mis on kombinatsioon sinu valitud aktsiatest.
                     X-teljel on risk (kui palju portfelli väärtus kõigub), Y-teljel on oodatav 
                     tootlus. Roheline joon on efektiivsuse piirjoon (parimad portfellid),
                     Oranž katkendjoon on kapitali allokatsioonijoon (CAL). Tärn märgib matemaatiliselt optimaalset punkti. Oleneb, kas oled valinud minimiseerida riski või maksimeerida Sharpe'i suhet."
                 ),
                 plotlyOutput("efektiivsuse_kover", height = "520px"),
                 br(),
                 uiOutput("optimaalne_info")
        ),
        
        # Vaheleht 2: Optimaalsed kaalud
        tabPanel("Optimaalne portfell",
                 br(),
                 div(class = "info-box",
                     strong("Kuhu raha paigutada?"),
                     " Tulpdiagramm näitab, kui suure osa oma rahast peaks optimaalse
                     portfelli järgi igasse aktsiasse paigutama."
                 ),
                 fluidRow(
                   column(6, plotlyOutput("tulp_diagramm", height = "420px")), 
                   column(6, 
                          br(), br(),
                          tableOutput("kaalud_tabel")
                   )
                 )
        ),
        
        # Vaheleht 3: Järeltestimine
        tabPanel("Backtesting ehk järeltestimine",
                 br(),
                 div(class = "info-box",
                     strong("Kuidas oleks portfell ajaperioodi jooksul tegelikult käitunud?"),
                     " Rakendame leitud optimaalsed kaalud ajaloolistele andmetele ja võrdleme seda S&P 500 indeksiga (SPY)."
                 ),
                 uiOutput("bt_statistikud"), 
                 br(),
                 plotlyOutput("bt_graafik", height = "400px")
        ),
        
        # Vaheleht 4: Interaktiivne kaalude muutmine
        tabPanel("Interaktiivne kaalude muutmine",
                 br(),
                 div(class = "info-box",
                     strong("Muuda portfelli kaale!"),
                     " Lohista kaalusid ja vaata reaalajas kuidas portfelli parameetrid muutuvad. Lilla ring näitab sinu valitud kaalude portfelli graafikul."
                 ),
                 wellPanel(style = "background: white;", uiOutput("mida_kui_sliders")),
                 uiOutput("mida_kui_metriku"),
                 br(),
                 plotlyOutput("mida_kui_graafik", height = "420px")
        ),
        
        # Vaheleht 5: Ajalugu
        tabPanel("Aktsiate ajalugu",
                 br(),
                 div(class = "info-box",
                     strong("Kuidas aktsiad on aja jooksul käitunud?"),
                     " Oleme kõigi aktsiate algushinnaks võtnud 1. Nii on lihtsam aktsiaid omavahel võrrelda ja 
                     saab näha kui palju on iga aktsia ajaloo jooksul tõusnud või langenud."
                 ),
                 plotlyOutput("ajaloo_graafik", height = "480px")
        ),
        
        # Vaheleht 6: Selgitused
        tabPanel("Selgitused",
                 br(),
                 fluidRow(
                   column(8,
                          div(class = "info-box",
                              h4("Mis on hajutamine?"),
                              p("Hajutamine tähendab, et sa ei panusta ainult ühele aktsiale.
                              Kui sul on ainult üks aktsia ja see kukub 50%, kaotad poole oma rahast.
                              Aga kui sul on 10 erinevat aktsiat erinevatest sektoritest, siis ühe aktsia
                              langus ei riku kogu portfelli tootlust. Teiste aktsiate tootlus võib olla positiivne ja sellega hajutad sa riske.")
                          ),
                          div(class = "info-box",
                              h4("Mida tähendab risk?"),
                              p("Siin arvutuses tähendab risk standardhälvet. See näitab, kui palju
                              portfelli igakuised tootlused keskmisest kõrvale kalduvad. Väike
                              standardhälve tähendab stabiilset portfelli. Suur standardhälve tähendab, et aktsiatel on suuremad
                              kõikumised nii üles kui alla.")
                          ),
                          div(class = "info-box",
                              h4("Kuidas efektiivsuse kõverast aru saada?"),
                              p("Efektiivsuse kõver on meie näite puhul Monte-Carlo simulatsiooni abil loodud graafiku ülemine äär. Seal on portfellid, mis annavad
                              suurima võimaliku tootluse iga riskitaseme juures. Kõige halvem valik on olla
                              graafiku alumises paremas nurgas (kõrge risk, madal tootlus).")
                          ),
                          div(class = "info-box",
                              h4("Mis on lühikeseks müük?"),
                              p("Lühikeseks müük tähendab seda, et teie laenate aktsia,
                              müüte selle kohe maha ja loodate, et saate aktsia hiljem odavamalt tagasi osta ja teenitava tulu endale
                              jätta. Kui lühikeseks müük on lubatud, siis võivad kaalud olla negatiivsed (nt -0.2),
                              mis tähendab et sa panustad sellele, et aktsia väärtus langeb. See on pigem riskantne strateegia.")
                          ),
                          div(class = "info-box",
                              h4("Kuidas valida Monte-Carlo simulatsioonide arv?"),
                              p("Monte-Carlo simulatsioon genereerib juhuslikke aktsiate osakaale, et kaardistada kõikvõimalikke portfelle.
                              Põhireegel on: mida rohkem erinevaid aktsiaid sa analüüsi kaasad, seda suurem peaks olema ka simulatsioonide arv. 
                              Kui sul on portfellis vaid 2–3 aktsiat, piisab heaks ülevaateks täiesti 500–1000 simulatsioonist, sest võimalikke kombinatsioone on vähe. 
                              Kui aga valid näiteks 10 või enam aktsiat, kasvab võimalike kaalude jaotuste matemaatiline arv. Sellisel juhul tuleks efektiivsuse piirjoone leidmiseks valida vähemalt 5000 simulatsiooni, et programm suudaks kõik olulisemad variandid läbi proovida.")
                          ),
                          div(class = "info-box",
                              h4("Mis on Sharpe'i suhtarv?"),
                              p("Sharpe'i suhtarv näitab, kui palju tootlust saad iga
                              riskiühiku kohta (võrreldes riskivaba intressiga ~3% aastas, mis on selline standartne valik riskivabaks intressiks finantsmatemaatika õpikutes ja teoorias).
                              Sharpe = (tootlus − riskivaba määr) / risk.
                              Kõrgem Sharpe = parem risk-tootlus suhe.")
                          )
                   )
                 )
        ),
        
        # Vaheleht 7: Matemaatika
        tabPanel("Matemaatika",
                 withMathJax(),
                 br(),
                 div(class = "well", style = "background-color: #ffffff;",
                     h3("Mudeli matemaatiline taust"),
                     p("Selles rakenduses kasutame Markowitzi portfelliteooriat (n väärtpaberi korral),
                     et leida optimaalne varade jaotus. Alljärgnevad valemid tuginevad Sissejuhatus Finantsmatemaatikasse kursuse materjalidele."),
                     
                     hr(),
                     
                     h4("1. Portfelli oodatav tulusus"),
                     p("Kuna portfelli oodatav tulusus on üksikute aktsiate oodatavate tulususte kaalutud keskmine, on maatrikskujul portfelli oodatav tulusus leitav valemiga:"),
                     p("$$ \\mu_V = m w^T $$"),
                     tags$ul(
                       tags$li("\\( \\mu_V \\) - portfelli oodatav tulusus"),
                       tags$li("\\( m \\) - aktsiate oodatavate tulususte vektor"),
                       tags$li("\\( w \\) - aktsiate osakaalude (kaalude) ridade vektor")
                     ),
                     
                     hr(),
                     
                     h4("2. Portfelli risk (dispersioon ja standardhälve)"),
                     p("Riski hindamisel tuleb arvesse võtta aktsiate omavahelist koosliikumist. Portfelli dispersioon on leitav ruutvormina:"),
                     p("$$ \\sigma_V^2 = w C w^T $$"),
                     p("Standardhälbe ehk portfelli riski saamiseks võtame dispersioonist ruutjuure:"),
                     p("$$ \\sigma_V = \\sqrt{w C w^T} $$"),
                     tags$ul(
                       tags$li("\\( \\sigma_V \\) - portfelli standardhälve (risk)"),
                       tags$li("\\( C \\) - aktsiate tulususte kovariatsioonimaatriks")
                     ),
                     
                     hr(),
                     
                     h4("3. Kapitali allokatsioonijoon (CAL)"),
                     p("Kapitali allokatsioonijoon kirjeldab kõiki võimalikke portfelle, mis tekivad siis, kui kombineerida riskivaba vara ja üks kindel riskne portfell. 
                     Meie rakenduses on selleks riskseks portfelliks optimaalne portfell."),
                     p("Kapitali allokatsioonijoone võrrand on:"),
                     p("$$ E(R_C) = r_F + \\frac{E(R_P) - r_F}{\\sigma_P} \\sigma_C $$"),
                     tags$ul(
                       tags$li("\\( E(R_C) \\) - kombineeritud portfelli oodatav tootlus"),
                       tags$li("\\( r_F \\) - riskivaba tulumäär"),
                       tags$li("\\( E(R_P) \\) - riskse portfelli oodatav tootlus"),
                       tags$li("\\( \\sigma_P \\) - riskse portfelli standardhälve"),
                       tags$li("\\( \\sigma_C \\) - kombineeritud portfelli risk")
                     ),
                     p("Sirge tõus ehk kordaja"),
                     p("$$ \\frac{E(R_P) - r_F}{\\sigma_P} $$"),
                     p("näitab, kui palju lisatootlust saadakse ühe riskiühiku kohta. 
                     See ongi sisuliselt riskse portfelli Sharpe'i suhtarv."),
                     p("Kui valida riskseks portfelliks turuportfell ehk suurima Sharpe'i suhtarvuga portfell, 
                     siis on kapitali allokatsioonijoon kõige järsema võimaliku tõusuga sirge, mis algab punktist \\( (0, r_F) \\)."),
                
                     
                     hr(),
                     
                     h4("4. Sharpe'i suhtarvu maksimeerimine (Turuportfelli leidmine)"),
                     p("Optimeerimisel püüab algoritm leida kaalud, mis annavad suurima riskipreemia iga võetud riskistandardi kohta. Matemaatiliselt taandub see järgmise funktsiooni maksimeerimisele:"),
                     p("$$ F(w) = \\frac{m w^T - r_F}{\\sqrt{w C w^T}} \\longrightarrow \\max $$"),
                     p("Seda tehakse tingimusel, et kaalude summa on üks (\\( u w^T = 1 \\), kus \\( u \\) on ühtedest koosnev vektor). Kui lühikeseks müük pole lubatud, lisandub tingimus \\( w \\ge 0 \\)."),
                     tags$ul(
                       tags$li("\\( r_F \\) - riskivaba tulumäär")
                     )
                     
                 )
        )
      )
    )
  )
)

#-----------------------------------------------------------------------
# SERVER
#--------------------------------------------------------------------------------

# Reaktiivsed väärtused hoiavad andmeid mälus ja tagavad, et UI uuendab ennast kohe, kui andmed muutuvad.
server <- function(input, output, session) {
  
  rv <- reactiveValues(
    andmed        = NULL,
    spy_andmed    = NULL,
    tootlused_m   = NULL,
    tootlused_df  = NULL,
    spy_tootlused = NULL,
    oodatavad     = NULL,
    kov           = NULL,
    sim           = NULL,
    opt_kaalud    = NULL,
    symbolid      = NULL,
    viga          = NULL,
    otsingu_tulemused = NULL
  )

  # Otsing — R teeb Yahoo Finance päringu kui vajutatakse "Otsi"
  observeEvent(input$otsing_nupp, {
    q <- trimws(input$otsing_tekst)
    if (nchar(q) < 1) return()

    rv$otsingu_tulemused <- tryCatch({
      url <- paste0(
        "https://query2.finance.yahoo.com/v1/finance/search?q=",
        utils::URLencode(q, reserved = TRUE),
        "&quotesCount=10&newsCount=0&enableFuzzyQuery=true"
      )
      parsed <- jsonlite::fromJSON(url)
      quotes <- parsed$quotes
      if (is.null(quotes) || nrow(quotes) == 0) return(data.frame())
      quotes <- quotes[quotes$quoteType %in% c("EQUITY","ETF","MUTUALFUND"), ]
      if (nrow(quotes) == 0) return(data.frame())
      data.frame(
        symbol = quotes$symbol,
        nimi   = ifelse(!is.na(quotes$shortname) & quotes$shortname != "",
                        quotes$shortname, quotes$symbol),
        stringsAsFactors = FALSE
      )
    }, error = function(e) data.frame())
  })

  # Otsingutulemuste kuvamine nuppudena
  output$otsingu_tulemused_ui <- renderUI({
    res <- rv$otsingu_tulemused
    if (is.null(res) || nrow(res) == 0) return(NULL)

    nupud <- lapply(seq_len(nrow(res)), function(i) {
      sym  <- res$symbol[i]
      nimi <- res$nimi[i]
      juba_valitud <- sym %in% input$symbolid
      div(style = "display:flex; justify-content:space-between; align-items:center;
                   padding:4px 6px; border-bottom:1px solid #eee; font-size:13px;",
        span(strong(sym), " – ", nimi),
        if (juba_valitud) {
          span(style = "color:#27ae60; font-size:12px;", "✓ valitud")
        } else {
          actionButton(paste0("lisa_", sym), "+ Lisa",
                       style = "padding:2px 8px; font-size:12px; height:26px;")
        }
      )
    })
    div(style = "border:1px solid #dee2e6; border-radius:4px; margin-bottom:8px;",
        nupud)
  })

  # Iga "Lisa" nupu kuulaja — lisab aktsia selectizeInput-i
  observe({
    res <- rv$otsingu_tulemused
    if (is.null(res) || nrow(res) == 0) return()
    lapply(seq_len(nrow(res)), function(i) {
      sym <- res$symbol[i]
      observeEvent(input[[paste0("lisa_", sym)]], {
        praegused <- isolate(input$symbolid)
        if (!sym %in% praegused) {
          updateSelectizeInput(session, "symbolid",
            choices  = c(setNames(c(praegused, sym), c(praegused, sym))),
            selected = c(praegused, sym)
          )
        }
      }, ignoreInit = TRUE)
    })
  })

  # Käivitub, kui vajutatakse nuppu "Arvuta portfell" 
  observeEvent(input$arvuta, {
    rv$viga <- NULL 

    symbolid <- input$symbolid
    symbolid <- symbolid[nchar(trimws(symbolid)) > 0]
    
    if (length(symbolid) < 2) {
      rv$viga <- "Palun sisesta vähemalt 2 aktsiasümbolit."
      return()
    }
    
    withProgress(message = "Laen andmeid...", value = 0, {
      
      incProgress(0.1, detail = "Yahoo Finance...")
      
      kõik_symbolid <- unique(c(symbolid, "SPY"))
      
      kõik_andmed <- tryCatch(
        lae_andmed(kõik_symbolid, input$periood[1], input$periood[2]),
        error = function(e) NULL
      )
      
      if (is.null(kõik_andmed) || nrow(kõik_andmed) == 0) {
        rv$viga <- "Andmete laadimine ebaõnnestus. Kontrolli sümboleid ja perioodi."
        return()
      }
      
      leitud <- unique(kõik_andmed$symbol)
      puuduvad <- setdiff(symbolid, leitud)
      if (length(puuduvad) > 0) {
        rv$viga <- paste("Järgmisi sümboleid ei leitud:", paste(puuduvad, collapse = ", "))
        return()
      }
      
      rv$andmed     <- kõik_andmed %>% filter(symbol != "SPY")
      rv$spy_andmed <- kõik_andmed %>% filter(symbol == "SPY")
      
      incProgress(0.2, detail = "Arvutan tootlusi...")
      tootlused_pikk <- arvuta_tootlused(rv$andmed)
      tootlused_m    <- tootlused_maatriksiks(tootlused_pikk)
      tootlused_df   <- tootlused_maatriksiks_kuupaevadega(tootlused_pikk) 
      
      if (nrow(tootlused_m) < 12) {
        rv$viga <- "Liiga vähe andmeid. Vali pikem ajaperiood (min 1 aasta)."
        return()
      }
      
      rv$tootlused_m  <- tootlused_m
      rv$tootlused_df <- tootlused_df
      rv$symbolid     <- colnames(tootlused_m)
      
      spy_tootlused_pikk <- arvuta_tootlused(rv$spy_andmed)
      rv$spy_tootlused   <- spy_tootlused_pikk %>%
        filter(date %in% tootlused_df$date) %>%
        arrange(date)
      
      incProgress(0.1, detail = "Statistikud...")
      rv$oodatavad <- colMeans(tootlused_m)
      rv$kov       <- cov(tootlused_m)
      
      incProgress(0.3, detail = "Monte Carlo simulatsioon...")
      rv$sim <- monte_carlo(
        rv$oodatavad, rv$kov,
        n_sim      = input$n_sim,
        luhi_muuk  = input$luhi_muuk
      )
      
      incProgress(0.2, detail = "Optimeerin...")
      opt <- optimeeri_portfell(
        rv$oodatavad, rv$kov,
        eesmärk    = input$eesmärk,
        luhi_muuk  = input$luhi_muuk
      )
      rv$opt_kaalud <- opt$kaalud
      names(rv$opt_kaalud) <- names(rv$oodatavad)
      
      incProgress(0.1, detail = "Valmis!")
    })
  })
  
  output$viga_ui <- renderUI({
    req(rv$viga) 
    div(class = "warning-box", style = "color:#e74c3c;",
        icon("exclamation-triangle"), " ", rv$viga)
  })
  
  output$efektiivsuse_kover <- renderPlotly({
    req(rv$sim, rv$opt_kaalud, rv$oodatavad, rv$kov) 
    
    sim <- rv$sim
    piirjoon <- efektiivuse_kõver(sim)
    
    opt_r    <- portfelli_tootlus(rv$opt_kaalud, rv$oodatavad)
    opt_risk <- portfelli_risk(rv$opt_kaalud, rv$kov)
    opt_sh   <- portfelli_sharpe(rv$opt_kaalud, rv$oodatavad, rv$kov)
    rf_kuu   <- 0.03/12
    
    eesmärk_tekst <- if (input$eesmärk == "max_sharpe") "Max Sharpe" else "Min Risk"
    
    # Arvutame Kapitali Allokatsioonijoone (CAL)
    
    # Aastased väärtused
    opt_r_annual    <- (1 + opt_r)^12 - 1
    opt_risk_annual <- opt_risk * sqrt(12)
    rf_annual       <- (1 + rf_kuu)^12 - 1
    
    cal_slope <- (opt_r - rf_kuu) / opt_risk
    cal_x_max <- max(sim$risk, opt_risk, na.rm = TRUE) * 1.35
    cal_x <- seq(0, cal_x_max, length.out = 300)
    cal_y <- rf_kuu + cal_slope * cal_x
    
    #Graafik
    plot_ly() %>%
      #Sim portfellid (MC)
      add_trace(
        data = sim, x = ~risk, y = ~tootlus,
        type = "scatter", mode = "markers",
        marker = list(color = ~sharpe, colorscale = "Viridis", size = 4, opacity = 0.6,
                      colorbar = list(title = "Sharpe")),
        text  = ~paste0("Tootlus: ", round(tootlus*100,2), "%<br>",
                        "Risk: ", round(risk*100,2), "%<br>",
                        "Sharpe: ", round(sharpe,3)),
        hoverinfo = "text", name = "Simuleeritud portfellid"
      ) %>%
      #Efektiivsuse piirjoon
      add_trace(
        data = piirjoon, x = ~risk, y = ~tootlus,
        type = "scatter", mode = "lines",
        line = list(color = "#2ecc71", width = 3),
        hoverinfo = "skip", name = "Efektiivsuse piirjoon"
      ) %>%
      #CAL
      add_trace(
        x = cal_x, y = cal_y,
        type = "scatter", mode = "lines",
        line = list(color = "#e67e22", width = 2, dash = "dash"),
        hoverinfo = "skip", name = "Kapitali allokatsioonijoon (CAL)"
      ) %>%
      #Riskivaba määr
      add_trace(
        x = 0, y = rf_kuu,
        type = "scatter", mode = "markers",
        marker = list(symbol = "diamond", size = 12, color = "#e67e22"),
        text = paste0("<b>Riskivaba määr</b><br>≈ 3% aastas"), hoverinfo = "text", name = "Riskivaba määr"
      ) %>%
      #Optimaalne portfell (täheke)
      add_trace(
        x = opt_risk, y = opt_r,
        type = "scatter", mode = "markers",
        marker = list(symbol = "star", size = 20, color = "#e74c3c", line = list(color = "white", width = 2)),
        text = paste0("<b>", eesmärk_tekst, "</b><br>",
                      "Tootlus: ", round(opt_r*100,2), "%<br>",
                      "Risk: ", round(opt_risk*100,2), "%<br>",
                      "Sharpe: ", round(opt_sh,3)),
        hoverinfo = "text", name = paste("Optimaalne (", eesmärk_tekst, ")")
      ) %>%
      layout(
        xaxis = list(title = "Risk (standardhälve, kuine)", tickformat = ".1%"),
        yaxis = list(title = "Oodatav tootlus (kuine)", tickformat = ".2%"),
        legend = list(orientation = "h", y = -0.15),
        hovermode = "closest",
        plot_bgcolor  = "#f8f9fa"
      )
  })
  
  # Optimaalse portfelli peamiste andmete kuvamine
  output$optimaalne_info <- renderUI({
    req(rv$opt_kaalud, rv$oodatavad, rv$kov)
    r  <- portfelli_tootlus(rv$opt_kaalud, rv$oodatavad)
    s  <- portfelli_risk(rv$opt_kaalud, rv$kov)
    sh <- portfelli_sharpe(rv$opt_kaalud, rv$oodatavad, rv$kov)
    
    fluidRow(
      column(3, div(class="stat-box", strong("Kuu tootlus"), br(), h4(paste0(round(r*100,2), "%")))),
      column(3, div(class="stat-box", strong("Kuu risk (std)"), br(), h4(paste0(round(s*100,2), "%")))),
      column(3, div(class="stat-box", strong("Sharpe suhtarv"), br(), h4(round(sh,3)))),
      column(3, div(class="stat-box", strong("Aastane tootlus"), br(), h4(paste0(round(((1+r)^12 - 1)*100,1), "%"))))
    )
  })
  
  # Optimaalse portfelli tulpdiagramm (kaalude visualiseerimiseks)
  output$tulp_diagramm <- renderPlotly({
    req(rv$opt_kaalud)
    kaalud <- rv$opt_kaalud * 100 
    
    # Määrame suuna (kas tegu on pika või lühikese positsiooniga) värvimise jaoks
    df <- data.frame(
      Aktsia = names(kaalud),
      Kaal = as.numeric(kaalud),
      Suund = ifelse(kaalud >= 0, "Pikk positsioon (Ost)", "Lühike positsioon (Müük)")
    )
    df <- df[order(-df$Kaal), ]
    df$Aktsia <- factor(df$Aktsia, levels = df$Aktsia)
    
    plot_ly(data = df, x = ~Aktsia, y = ~Kaal, type = "bar",
            color = ~Suund,
            colors = c("Lühike positsioon (Müük)" = "#e74c3c", "Pikk positsioon (Ost)" = "#2ecc71"),
            text = ~paste0(round(Kaal, 1), "%"), textposition = "auto",
            hoverinfo = "text", hovertext = ~paste0("<b>", Aktsia, "</b><br>Osakaal: ", round(Kaal, 2), "%")
    ) %>%
      layout(xaxis = list(title = ""), yaxis = list(title = "Osakaal portfellis (%)", ticksuffix = "%"),
             showlegend = TRUE, legend = list(orientation = "h", y = -0.2), barmode = "relative")
  })
  
  # Optimaalse portfelli kaalud numbritena tabelis
  output$kaalud_tabel <- renderTable({
    req(rv$opt_kaalud, rv$oodatavad)
    data.frame(
      Aktsia = names(rv$opt_kaalud),
      `Kaal (%)` = round(rv$opt_kaalud * 100, 2),
      `Oodatav tootlus (%)` = round(rv$oodatavad * 100, 3),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  # Järeltestimise (Backtesting) tabel ja arvutused
  output$bt_statistikud <- renderUI({
    req(rv$opt_kaalud, rv$tootlused_df, rv$spy_tootlused)
    
    bt_port <- tagasitesti_portfell(rv$opt_kaalud, rv$tootlused_df)
    st_port <- tagasitesti_statistikud(bt_port)
    
    spy_df <- data.frame(date = rv$spy_tootlused$date, SPY = rv$spy_tootlused$tootlus) %>% 
      filter(date %in% rv$tootlused_df$date)
    
    if (nrow(spy_df) > 1) {
      bt_spy <- tagasitesti_portfell(c(SPY = 1), spy_df)
      st_spy <- tagasitesti_statistikud(bt_spy)
    }
    
    fmt_pct <- function(x) paste0(round(x * 100, 1), "%")
    
    fluidRow(
      column(6, div(class="stat-box", h4("Sinu portfell (testitud)"),
                    p("Aastane tootlus: ", strong(fmt_pct(st_port$ann_tootlus))),
                    p("Aastane risk: ", strong(fmt_pct(st_port$ann_risk))),
                    p("Sharpe: ", strong(round(st_port$sharpe,2))),
                    p("Kogu perioodi kasv: ", strong(fmt_pct(st_port$kogu_kasv)))
      )),
      column(6, div(class="stat-box", h4("S&P 500 (Turg)"),
                    p("Aastane tootlus: ", strong(fmt_pct(st_spy$ann_tootlus))),
                    p("Aastane risk: ", strong(fmt_pct(st_spy$ann_risk))),
                    p("Sharpe: ", strong(round(st_spy$sharpe,2))),
                    p("Kogu perioodi kasv: ", strong(fmt_pct(st_spy$kogu_kasv)))
      ))
    )
  })
  
  # Järeltestimise (Backtesting) graafik
  output$bt_graafik <- renderPlotly({
    req(rv$opt_kaalud, rv$tootlused_df, rv$spy_tootlused)
    
    bt_port <- tagasitesti_portfell(rv$opt_kaalud, rv$tootlused_df)
    spy_df  <- data.frame(date = rv$spy_tootlused$date, SPY = rv$spy_tootlused$tootlus) %>% 
      filter(date %in% rv$tootlused_df$date)
    bt_spy  <- tagasitesti_portfell(c(SPY = 1), spy_df)
    
    plot_ly() %>%
      add_trace(data = bt_port, x = ~date, y = ~kumulatiiv, type = "scatter", mode = "lines",
                line = list(color = "#2ecc71", width = 3), name = "Optimaalne portfell",
                fill = "tozeroy", fillcolor = "rgba(46, 204, 113, 0.1)") %>% 
      add_trace(data = bt_spy, x = ~date, y = ~kumulatiiv, type = "scatter", mode = "lines",
                line = list(color = "#95a5a6", width = 2, dash = "dot"), name = "S&P 500 (SPY)") %>%
      layout(xaxis = list(title = "Kuupäev"), yaxis = list(title = "Kordaja (Algus = 1)", tickformat = ".2f"),
             hovermode = "x unified", legend = list(orientation = "h", y = -0.15))
  })
  
  # Interaktiivsed liugurid (kasutaja portfelli katsetamiseks)
  output$mida_kui_sliders <- renderUI({
    req(rv$opt_kaalud)
    symbolid <- names(rv$opt_kaalud)
    
    slider_min <- if (isTRUE(input$luhi_muuk)) -50 else 0
    slider_max <- if (isTRUE(input$luhi_muuk)) 150 else 100 #uus slider max
    
    sliders <- lapply(seq_along(symbolid), function(i) {
      sym <- symbolid[i]
      val <- max(min(round(rv$opt_kaalud[i] * 100), slider_max), slider_min)
      column(3, sliderInput(paste0("mk_", sym), sym,
                            min = slider_min, max = slider_max,
                            value = val, step = 1, post = "%"))
    })
    
    fluidRow(sliders)
  })
  
  # Interaktiivse portfelli statistika arvutamine reaalajas
  output$mida_kui_metriku <- renderUI({
    req(rv$opt_kaalud, rv$oodatavad, rv$kov)
    symbolid <- names(rv$opt_kaalud)
    
    kaalud_raw <- sapply(symbolid, function(sym) {
      val <- input[[paste0("mk_", sym)]]
      if (is.null(val)) rv$opt_kaalud[sym] * 100 else val 
    })
    
    summa <- sum(kaalud_raw)
    kaalud <- kaalud_raw / 100 
    
    mk_r  <- portfelli_tootlus(kaalud, rv$oodatavad)
    mk_s  <- portfelli_risk(kaalud, rv$kov)
    mk_sh <- portfelli_sharpe(kaalud, rv$oodatavad, rv$kov)
    
    summa_varv <- if(abs(summa - 100) < 1) "black" else "red"
    
    fluidRow(
      column(3, div(class="stat-box", strong("Sinu tootlus"), br(), h4(paste0(round(mk_r*100,2), "%")))),
      column(3, div(class="stat-box", strong("Sinu risk"), br(), h4(paste0(round(mk_s*100,2), "%")))),
      column(3, div(class="stat-box", strong("Sinu Sharpe"), br(), h4(round(mk_sh,3)))),
      column(3, div(class="stat-box", strong("Kaalude summa"), br(), h4(style = paste0("color:", summa_varv, ";"), paste0(summa, "%"))))
    )
  })
  
  # Interaktiivne graafik
  output$mida_kui_graafik <- renderPlotly({
    req(rv$sim, rv$opt_kaalud, rv$oodatavad, rv$kov)
    symbolid <- names(rv$opt_kaalud)
    
    kaalud_raw <- sapply(symbolid, function(sym) {
      val <- input[[paste0("mk_", sym)]]
      if (is.null(val)) rv$opt_kaalud[sym] * 100 else val
    })
    kaalud <- kaalud_raw / 100
    
    mk_r    <- portfelli_tootlus(kaalud, rv$oodatavad)
    mk_risk <- portfelli_risk(kaalud, rv$kov)
    
    opt_r    <- portfelli_tootlus(rv$opt_kaalud, rv$oodatavad)
    opt_risk <- portfelli_risk(rv$opt_kaalud, rv$kov)
    
    sim <- rv$sim
    piirjoon <- efektiivuse_kõver(sim)
    
    plot_ly() %>%
      add_trace(data = sim, x = ~risk, y = ~tootlus, type = "scatter", mode = "markers",
                marker = list(color = "#bdc3c7", size = 4), name = "Simulatsioonid", hoverinfo = "skip") %>%
      add_trace(data = piirjoon, x = ~risk, y = ~tootlus, type = "scatter", mode = "lines",
                line = list(color = "#2ecc71", width = 2), name = "Piirjoon") %>%
      add_trace(x = opt_risk, y = opt_r, type = "scatter", mode = "markers",
                marker = list(symbol = "star", size = 20, color = "#e74c3c", line = list(color = "white", width = 1)),
                name = "Optimaalne", hoverinfo = "none") %>%
      add_trace(x = mk_risk, y = mk_r, type = "scatter", mode = "markers",
                marker = list(symbol = "circle", size = 16, color = "#9b59b6", line = list(color = "white", width = 2)),
                text = paste0("<b>Sinu valik</b><br>Tootlus: ", round(mk_r*100,2), "%<br>Risk: ", round(mk_risk*100,2), "%"),
                hoverinfo = "text", name = "Sinu valik") %>%
      layout(xaxis = list(title = "Risk (std)", tickformat=".1%"), yaxis = list(title = "Oodatav tootlus", tickformat=".2%"),
             legend = list(orientation = "h", y = -0.15))
  })
  
  # Aktsiate ajaloolise käitumise graafik
  output$ajaloo_graafik <- renderPlotly({
    req(rv$andmed)
    
    norm <- rv$andmed %>%
      group_by(symbol) %>%
      arrange(date) %>%
      mutate(norm_hind = adjusted / first(adjusted)) %>%
      ungroup()
    
    p <- plot_ly(data = norm, x = ~date, y = ~norm_hind, color = ~symbol, type = "scatter", mode = "lines",
                 text = ~paste0(symbol, "<br>", format(date, "%b %Y"), "<br>Muutus: ", round((norm_hind-1)*100, 1), "%"),
                 hoverinfo = "text", line = list(width = 2))
    
    if (!is.null(rv$spy_andmed) && nrow(rv$spy_andmed) > 0) {
      spy_norm <- rv$spy_andmed %>%
        arrange(date) %>%
        mutate(norm_hind = adjusted / first(adjusted))
      p <- p %>%
        add_trace(data = spy_norm, x = ~date, y = ~norm_hind, type = "scatter", mode = "lines",
                  line = list(color = "#95a5a6", width = 2, dash = "dot"),
                  text = ~paste0("S&P 500 (SPY)<br>", format(date, "%b %Y"), "<br>Muutus: ", round((norm_hind-1)*100, 1), "%"),
                  hoverinfo = "text", name = "S&P 500", showlegend = TRUE)
    }
    
    p %>%
      layout(xaxis = list(title = "Kuupäev"), yaxis = list(title = "Hind (algushinnaga 1)", tickformat = ".2f"),
             hovermode = "x unified", legend = list(orientation = "h", y = -0.15))
  })
}

# Käivitame äpi
shinyApp(ui = ui, server = server)