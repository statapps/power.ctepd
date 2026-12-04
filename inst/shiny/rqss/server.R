server<-function(input,output){
  output$Additional_coefficients<-renderUI({
    lapply(2:input$covariates, function(i) {
      numericInput(inputId = paste0("c", i), label = paste("delta", i),value = NULL)
    })

  })



  output$Positions<-renderUI({
    lapply(2:input$xpos, function(i) {
      numericInput(inputId = paste0("xpos", i), label = paste("Position of Interest", i),value = i+1)
    })
  })
  output$summary <- renderPrint({
    poss=input$xpos1
    if (input$xpos>1){
    for (l in 2:input$xpos){
      poss=c(poss,input[[paste0("xpos", l)]])
    }
    }
    # pass the uniform limits too; NA limits fall back to mean and sd
    x<-rqfun(input$xmean,input$xsd,input$xdist, input$xterm, pos = poss, input$xmth,
             a = input$xa, b = input$xb)
    print(x)

    if(input$pw_or_n == 'Power') {
      n = input$n
      pwr = NULL
    } else {
      n = NULL
      pwr = input$pwr
    }
    delta=input$c1
    if (input$covariates>1){
     for (j in 2:input$covariates){
      delta=c(delta,input[[paste0("c", j)]])
     }
    }
    print(delta)
    # power.rq.test takes the coefficient vector with the intercept first
    beta = c(0, delta)
    pwn = NULL
    if (input$dist_or_resid=="Residual"){
    fileres<-input$file
    if (is.null(fileres))
      return("Waiting for data...")
    res<-read.table(file = fileres$datapath)
    res<-res[,1]
    if(is.numeric(res)==TRUE){
      # "norm" means the default normal kernel (NULL); an empty bandwidth means the default
      ks = if (input$kernel.smooth == "norm") NULL else as.numeric(input$kernel.smooth)
      bw = if (is.na(input$bw)) NULL else input$bw
      pwn = try(power.rq.test(x=x,n=n,sig.level = input$sig.level,power = pwr,tau = input$tau,sd = input$sd,
                  beta=beta,dist=res,kernel.smooth = ks,bw = bw,alternative = input$alternative))
    } else {
      return("The residual file must hold a single column of numbers.")
    }
    }
    else
      pwn = try(power.rq.test(x, n = n,sig.level = input$sig.level,power = pwr,tau = input$tau,sd = input$sd,
                  beta = beta,dist = input$dist,alternative = input$alternative))
    if(is.null(pwn) || inherits(pwn, 'try-error')) cat('Please input a set of validate parameters...\n')
    else print(pwn)
  })
}
