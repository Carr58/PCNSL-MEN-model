library(shiny)
library(caret)
library(randomForestSRC)

mydata <- read.csv(
  "input.csv",
  header = TRUE,
  check.names = FALSE
)

rownames(mydata) <- mydata[[1]]

mydata <- mydata[, -1]

colnames(mydata)[1:2] <- c("OS.time", "OS")

mydata$OS.time <- as.numeric(mydata$OS.time)
mydata$OS      <- as.numeric(mydata$OS)

for (col in names(mydata)) {
  if (is.integer(mydata[[col]])) {
    mydata[[col]] <- as.double(mydata[[col]])
  }
}

set.seed(3895)

index <- createDataPartition(
  mydata$OS,
  p = 0.7,
  list = FALSE
)

train <- mydata[index, ]
test  <- mydata[-index, ]

train <- as.data.frame(train)
test  <- as.data.frame(test)

str(train)
head(train)

trainlist <- list(
  Train = train,
  Test  = test
)

mm <- trainlist

est_data <- mm$Train

pre_var <- colnames(est_data)[-c(1, 2)]

est_dd <- est_data[, c("OS.time", "OS", pre_var)]

val_dd_list <- lapply(mm, function(x) {
  x[, c("OS.time", "OS", pre_var)]
})


formula <- as.formula(paste("Surv(OS.time, OS) ~", paste(c("ECOG","NLR","MYD88"), collapse = " + ")))
print(formula)

set.seed(5201314)
fit <- rfsrc(formula, 
             data = est_dd, 
             ntree = 1000, 
             nodesize = 5, 
             splitrule = 'logrank', 
             importance = TRUE, 
             proximity = TRUE, 
             forest = TRUE, 
             seed = 5201314)

print(fit)
training_vars <- c("ECOG", "NLR", "MYD88")

ui <- fluidPage(
  titlePanel("OS Prediction for PCNSL Patient"),
  sidebarLayout(
    sidebarPanel(
      lapply(training_vars, function(var) {
        if (var == "ECOG") {
          selectInput(var, label = var, choices = c("≤2" = 0, ">2" = 1))
        } else if (var == "NLR") {
          selectInput(var, label = var, choices = c("≤3.58" = 0, ">3.58" = 1))
        } else if (var == "MYD88") {
          selectInput(var, label = var, choices = c("WT" = 0, "Mutation" = 1))
        }  else {
          numericInput(var, label = var, value = ifelse(var == "ECOG", 1, 1))
        }
      }),
      submitButton("Predict")
    ),
    mainPanel(
      verbatimTextOutput("riskScore"),  
      tableOutput("predictionTable"),  
      plotOutput("survivalPlot")  
    )
  )
)

server <- function(input, output) {
  new_data <- reactive({
    new_data <- data.frame(
      lapply(training_vars, function(var) {
        input[[var]]
      })
    )
    colnames(new_data) <- training_vars
    new_data <- data.frame(lapply(new_data, function(x) {
      as.numeric(as.character(x))
    }))
    
    return(new_data)
  })
  predict_survival <- reactive({
    prediction <- predict(fit, newdata = new_data())
    survival_prob <- prediction$survival
    time_points <- prediction$time.interest
    time_points_of_interest <- c(0.5, 1, 2, 3) * 12 
    index_half_year <- which.min(abs(time_points - 6))
    index_one_year <- which.min(abs(time_points - 12))
    index_two_year <- which.min(abs(time_points - 24))
    index_three_year <- which.min(abs(time_points - 36))
    
    half_year_survival_rate <- survival_prob[index_half_year]
    one_year_survival_rate <- survival_prob[index_one_year]
    two_year_survival_rate <- survival_prob[index_two_year]
    three_year_survival_rate <- survival_prob[index_three_year]
    
    half_year_survival_rate_percent <- sprintf("%.2f%%", half_year_survival_rate * 100)
    one_year_survival_rate_percent <- sprintf("%.2f%%", one_year_survival_rate * 100)
    two_year_survival_rate_percent <- sprintf("%.2f%%", two_year_survival_rate * 100)
    three_year_survival_rate_percent <- sprintf("%.2f%%", three_year_survival_rate * 100)
    
    data.frame(
      Survival_Time = c("6 months", "1 year", "2 years", "3 years"),
      Survival_Rate = c(
        half_year_survival_rate_percent,
        one_year_survival_rate_percent,
        two_year_survival_rate_percent,
        three_year_survival_rate_percent
      )
    )
  })
  
  risk_score <- reactive({
    prediction <- predict(fit, newdata = new_data())
    
    risk_score <- prediction$predicted
    
    risk_score <- round(risk_score, 2)
    
    return(risk_score)
  })
  
  output$riskScore <- renderText({
    paste("Risk Score:", risk_score())
  })
  
  output$predictionTable <- renderTable({
    predict_survival()  
  }, rownames = FALSE)  
  
  output$survivalPlot <- renderPlot({
    prediction <- predict(fit, newdata = new_data())
    survival_prob <- prediction$survival
    time_points <- prediction$time.interest
    plot(time_points, survival_prob, type = "l", col = "blue",
         xlab = "Time (months)", ylab = "Survival Probability",
         main = "Survival Curve", ylim = c(0, 1), xaxt = "n") 
    axis(side = 1, at = seq(0, max(time_points), by = 6), labels = seq(0, max(time_points), by = 6))
    abline(v = c(6, 12, 24, 36), col = "red", lty = 2)
    text(x = 6, y = 0.9, "6 months", pos = 4, col = "red")
    text(x = 12, y = 0.9, "1 year", pos = 4, col = "red")
    text(x = 24, y = 0.9, "2 years", pos = 4, col = "red")
    text(x = 36, y = 0.9, "3 years", pos = 4, col = "red")
  })
}

shinyApp(ui = ui, server = server)

